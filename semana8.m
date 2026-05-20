% =========================================================================
% Procesamiento Numérico de Señal - Telemetría Biomédica
% =========================================================================
clear; clc;

%% DATOS DEL PROBLEMA
% Extraídos de la tabla del enunciado
t = 0:0.5:15;
V = [4.8120, 4.2635, 3.7541, 3.2804, 2.8387, 2.4236, 2.0314, 1.6583, ...
     1.3011, 1.2574, 1.1460, 0.8624, 0.6048, 0.3720, 0.1672, -0.0186, ...
     -0.1805, -0.3142, -0.3148, -0.2769, -0.2100, 0.0483, 0.2931, ...
     0.5185, 0.7214, 0.8982, 1.0456, 1.1618, 1.2465, 1.3001, 1.3228];

% =========================================================================
% CONFIGURACIÓN DE PARÁMETROS FALTANTES EN EL ENUNCIADO
% (Reemplaza estos valores con los que te hayan asignado)
% =========================================================================
t_interp   = [2.2, 8.8];       % Parte 1: Instantes para interpolar (Ejemplo)
t_deriv    = [5.0, 7.5, 10.0]; % Parte 2: Instantes para derivar (Ejemplo)
tolerancia = 0.01;             % Parte 3: Tolerancia para bisección (Ejemplo)

%% PARTE 1: INTERPOLACIÓN CON SPLINE CÚBICO NATURAL
fprintf('=== PARTE 1: INTERPOLACIÓN ===\n');

% 1. Construir el spline cúbico natural (ver función local al final del script)
[coef_a, coef_b, coef_c, coef_d] = calc_spline_natural(t, V);
fprintf('Spline cúbico natural construido con éxito.\n\n');

% 2 y 3. Estimar y comparar con interpolación lineal
for i = 1:length(t_interp)
    ti = t_interp(i);
    
    % Estimación con el Spline
    V_spline = eval_spline_natural(ti, t, coef_a, coef_b, coef_c, coef_d);
    
    % Estimación Lineal (usando interp1 de MATLAB)
    V_lineal = interp1(t, V, ti, 'linear');
    
    fprintf('Instante t = %.2f ms:\n', ti);
    fprintf('  - Voltaje estimado (Spline Natural) : %.4f V\n', V_spline);
    fprintf('  - Voltaje estimado (Lineal simple)  : %.4f V\n', V_lineal);
    fprintf('  - Diferencia entre métodos          : %.4f V\n\n', abs(V_spline - V_lineal));
end

fprintf('Comparación cualitativa:\n');
fprintf('La interpolación lineal asume cambios de voltaje a velocidad constante \n');
fprintf('(líneas rectas), generando vértices bruscos. El spline cúbico natural \n');
fprintf('crea una curva suave que preserva la continuidad de la velocidad y \n');
fprintf('aceleración (1ra y 2da derivada), siendo más fiel a la dinámica real del tejido.\n\n');

%% PARTE 2: DERIVACIÓN NUMÉRICA POR DIFERENCIAS CENTRADAS
fprintf('=== PARTE 2: DERIVADA NUMÉRICA ===\n');
h = 0.5; % Paso de la tabla

for i = 1:length(t_deriv)
    td = t_deriv(i);
    idx = find(t == td);
    
    if isempty(idx) || idx == 1 || idx == length(t)
        fprintf('Error: t = %.1f no es un punto central válido en los datos.\n', td);
    else
        % Fórmula de diferencias centradas: f'(x) = (f(x+h) - f(x-h)) / 2h
        derivada = (V(idx+1) - V(idx-1)) / (2 * h);
        
        fprintf('Derivada en t = %.1f ms: %.4f V/ms\n', td, derivada);
        fprintf('Interpretación física: ');
        if derivada > 0
            fprintf('Velocidad positiva. El tejido se está expandiendo/recuperando.\n\n');
        elseif derivada < 0
            fprintf('Velocidad negativa. El tejido se está contrayendo/comprimiendo.\n\n');
        else
            fprintf('Velocidad cero. El tejido está en un máximo/mínimo de deformación.\n\n');
        end
    end
end

%% PARTE 3: BÚSQUEDA DE RAÍCES POR BISECCIÓN
fprintf('=== PARTE 3: RAÍCES POR BISECCIÓN ===\n');

% 1. Identificar todos los intervalos de cruce por cero
cruces = [];
fprintf('Intervalos con cruce por cero identificados:\n');
for i = 1:length(t)-1
    if V(i) * V(i+1) < 0
        cruces = [cruces; t(i), t(i+1)];
        fprintf('  - Entre t = %.1f ms y t = %.1f ms\n', t(i), t(i+1));
    end
end

if ~isempty(cruces)
    % Usamos el primer intervalo detectado
    a = cruces(1, 1);
    b = cruces(1, 2);
    fprintf('\nIniciando bisección en el primer intervalo: [%.1f, %.1f]\n', a, b);
    
    % 2 y 3. Realizar estrictamente dos iteraciones manuales y reportar
    for iter = 1:2
        c = (a + b) / 2;
        % Se evalúa usando el modelo continuo del spline
        Va = eval_spline_natural(a, t, coef_a, coef_b, coef_c, coef_d);
        Vc = eval_spline_natural(c, t, coef_a, coef_b, coef_c, coef_d);
        
        if Va * Vc < 0
            b = c;
        else
            a = c;
        end
        fprintf('Iteración %d: Nuevo intervalo reducido -> [%.4f, %.4f] ms\n', iter, a, b);
    end
    
    % 4. Continuar hasta cumplir la tolerancia solicitada
    iter_total = 2;
    while (b - a) / 2 > tolerancia
        iter_total = iter_total + 1;
        c = (a + b) / 2;
        Va = eval_spline_natural(a, t, coef_a, coef_b, coef_c, coef_d);
        Vc = eval_spline_natural(c, t, coef_a, coef_b, coef_c, coef_d);
        
        if Va * Vc < 0
            b = c;
        else
            a = c;
        end
    end
    
    raiz_estimada = (a + b) / 2;
    fprintf('\nResultado Final:\n');
    fprintf('Raíz estimada tras %d iteraciones en total: t = %.4f ms\n', iter_total, raiz_estimada);
    fprintf('Margen de error de la raíz (tolerancia cumplida): +/- %.4f ms\n', (b - a)/2);
else
    fprintf('No se detectaron cruces por cero en los datos.\n');
end


% =========================================================================
% FUNCIONES LOCALES PARA EL SPLINE CÚBICO NATURAL
% =========================================================================

function [a, b, c, d] = calc_spline_natural(x, y)
    % Calcula los coeficientes de un Spline Cúbico Natural
    n = length(x);
    h = diff(x);
    a_coef = y;
    
    alpha = zeros(1, n-1);
    for i = 2:n-1
        alpha(i) = 3/h(i)*(a_coef(i+1)-a_coef(i)) - 3/h(i-1)*(a_coef(i)-a_coef(i-1));
    end
    
    l = ones(1, n); mu = zeros(1, n); z = zeros(1, n);
    for i = 2:n-1
        l(i) = 2*(x(i+1)-x(i-1)) - h(i-1)*mu(i-1);
        mu(i) = h(i)/l(i);
        z(i) = (alpha(i) - h(i-1)*z(i-1))/l(i);
    end
    
    % Condiciones naturales (segunda derivada nula en los extremos)
    l(n) = 1; z(n) = 0; c = zeros(1, n);
    b = zeros(1, n-1); d = zeros(1, n-1);
    
    for j = n-1:-1:1
        c(j) = z(j) - mu(j)*c(j+1);
        b(j) = (a_coef(j+1)-a_coef(j))/h(j) - h(j)*(c(j+1)+2*c(j))/3;
        d(j) = (c(j+1)-c(j))/(3*h(j));
    end
    a = a_coef(1:end-1);
end

function Y_est = eval_spline_natural(X_val, x, a, b, c, d)
    % Evalúa el spline cúbico en un punto dado
    idx = find(x <= X_val, 1, 'last');
    if idx == length(x)
        idx = idx - 1; % Para manejar la evaluación en el extremo superior
    end
    dx = X_val - x(idx);
    Y_est = a(idx) + b(idx)*dx + c(idx)*dx^2 + d(idx)*dx^3;
end