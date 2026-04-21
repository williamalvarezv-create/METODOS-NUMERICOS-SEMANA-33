%% 1. DEFINICIÓN DE PUNTOS (Ordenados para evitar cruces)
% Puntos que forman la silueta exterior (Contorno)
contorno = [3.0, 0.5; 2.0, 0.7; 1.2, 1.5; 0.8, 2.5; 0.8, 4.5; 0.8, 6.5; 1.0, 7.5; ...
            1.5, 7.8; 2.0, 7.5; 2.0, 5.5; 1.5, 4.5; 2.0, 4.0; 2.2, 5.0; 2.2, 8.5; ...
            2.8, 9.2; 3.3, 8.5; 3.3, 5.0; 3.5, 9.5; 4.2, 10.0; 4.8, 9.5; 4.8, 5.0; ...
            5.0, 5.0; 5.0, 8.5; 5.5, 9.2; 6.1, 8.5; 6.1, 5.0; 6.3, 4.0; 7.5, 4.5; ...
            8.5, 5.8; 9.0, 5.5; 8.2, 3.5; 7.5, 2.0; 6.5, 1.0; 5.0, 0.6; 4.0, 0.8; ...
            4.0, 0.5; 3.0, 0.5];

% Puntos que son detalles internos de la palma (se grafican como puntos solos)
internos = [2.5, 3.0; 4.0, 4.0; 5.5, 3.5; 3.0, 2.0; 5.0, 2.0; 4.0, 2.5; 3.5, 1.5; ...
            4.5, 1.5; 2.0, 4.0; 6.0, 3.0; 4.2, 6.0; 3.0, 6.0; 5.2, 6.0; 4.0, 8.0; 1.5, 3.0];

x = contorno(:,1)';
y = contorno(:,2)';
n = length(x);
t = 1:n;
ti = linspace(1, n, 1000);

%% 2. CÁLCULO DE LOS 4 MÉTODOS

% --- MÉTODO 1: NEWTON (Diferencias Divididas) ---
Dx = zeros(n,n); Dy = zeros(n,n); Dx(:,1) = x'; Dy(:,1) = y';
for j = 2:n
    for i = j:n
        Dx(i,j) = (Dx(i,j-1) - Dx(i-1,j-1)) / (t(i) - t(i-j+1));
        Dy(i,j) = (Dy(i,j-1) - Dy(i-1,j-1)) / (t(i) - t(i-j+1));
    end
end
xi_new = Dx(1,1); yi_new = Dy(1,1);
for j = 2:n
    p = 1; for k = 1:j-1, p = p .* (ti - t(k)); end
    xi_new = xi_new + Dx(j,j) * p; yi_new = yi_new + Dy(j,j) * p;
end

% --- MÉTODO 2: LAGRANGE ---
xi_lag = zeros(size(ti)); yi_lag = zeros(size(ti));
for k = 1:length(ti)
    L = ones(1, n);
    for i = 1:n
        for j = 1:n
            if i ~= j, L(i) = L(i) * (ti(k) - t(j)) / (t(i) - t(j)); end
        end
    end
    xi_lag(k) = sum(x .* L); yi_lag(k) = sum(y .* L);
end

% --- MÉTODO 3: MATRICIAL (Vandermonde/Polyfit) ---
cx = polyfit(t, x, n-1); cy = polyfit(t, y, n-1);
xi_mat = polyval(cx, ti); yi_mat = polyval(cy, ti);

% --- MÉTODO 4: SPLINE CÚBICO (El mejor para la mano) ---
xi_spl = spline(t, x, ti); yi_spl = spline(t, y, ti);

%% 3. VISUALIZACIÓN (4 Gráficas juntas)
figure('Color', 'w', 'Name', 'Comparativa de Métodos de Interpolación');

% Gráfica Newton
subplot(2,2,1);
plot(x, y, 'ko', xi_new, yi_new, 'g-', 'LineWidth', 1);
title('Método de Newton'); grid on; axis equal;
ylim([-2, 12]); xlim([-1, 10]);

% Gráfica Lagrange
subplot(2,2,2);
plot(x, y, 'ko', xi_lag, yi_lag, 'b-', 'LineWidth', 1);
title('Método de Lagrange'); grid on; axis equal;
ylim([-2, 12]); xlim([-1, 10]);

% Gráfica Matricial
subplot(2,2,3);
plot(x, y, 'ko', xi_mat, yi_mat, 'k-', 'LineWidth', 1);
title('Método Matricial'); grid on; axis equal;
ylim([-2, 12]); xlim([-1, 10]);

% Gráfica Spline Cúbico
subplot(2,2,4);
plot(x, y, 'ko', 'MarkerFaceColor', 'k'); hold on;
plot(internos(:,1), internos(:,2), 'k+'); % Puntos de detalle internos
plot(xi_spl, yi_spl, 'r-', 'LineWidth', 2);
title('Spline Cúbico (Final)'); grid on; axis equal;
ylim([-2, 12]); xlim([-1, 10]);