%% PRÁCTICA MECÁNICA DE VUELO
%Berta Fermosel García - 50252055E
clear; clc;
%% Hito 1: Definición del estenario y datos del avión

% Datos del avión y de la atmósfera
W = 32000;      % [N] Peso del avión
S = 20;         % [m^2] Superficie alar
rho = 1.225;    % [kg/m^3] Densidad del aire (asumiendo nivel del mar)
g = 9.81;       % [m/s^2] Aceleración de la gravedad

% Límites estructurales y aerodinámicos (Avión C-101)
n_max = 7.5;    % Límite estructural positivo (factor de carga máximo)
n_min = -3.9;   % Límite estructural negativo (factor de carga mínimo)
CLmax = 1.4;    % Coeficiente de sustentación máximo
CLmin = -0.8;   % Coeficiente de sustentación mínimo

% Datos para el análisis de la resistencia 
CD0 = 0.03;     % Coeficiente de resistencia parásita
k = 0.06;       % Factor de resistencia inducida
T_disp = 15800; % [N] Empuje máximo del motor
%% Hito 2: Cinemática y geometría de la maniobra

V = 140;        % [m/s] Velocidad de maniobra
R = 500;        % [m] Radio de curvatura
omega = V/R;    % [rad/s] Velocidad angular

Nt = 1000; %1000 instantes (cálculo posición y fuerzas)
t_final = (2*pi*R)/V; %tiempo que dura la maniobra
t = linspace(0, t_final, Nt); %reloj de la simulación
phi = omega * t; %ángulo de la circunferencia donde se encuentra el avión

% Cambio de curvatura
curv = ones(size(phi));
curv(phi > pi) = -1;

% Geometría de la trayectoria 

%Creamos 2 listas vacías (llenas de ceros) donde guardamos los m recorridos
%tanto en horizontal(x) como en vertical(z)
x = zeros(size(phi));
z = zeros(size(phi));
for i = 1:length(phi)
    if phi(i) <= pi  
        %Tramo AB: primer semicírculo (sube por la derecha)
        x(i) = R * sin(phi(i));
        z(i) = R * (1 - cos(phi(i)));
    else  %Tramo BC: segundo semicírculo
        x(i) = R * sin(phi(i)); 
        z(i) = 2*R + R * (1 + cos(phi(i))); 
    end
end

%% Hito 3:Equilibrio dinámico y cálculo de CL

% Cálculo de la presión dinámica (q)
q = 0.5 * rho * V^2;

% Cálculo del coeficiente de sustentación (CL) a lo largo de toda la 
% trayectoria
CL = (W ./ (q * S)) .* (curv .* (V^2 / (g * R)) + cos(phi));

%% Hito 4: Factor de carga y envolvente V-n 
n = (q * S .* CL) / W;

% Barrido en velocidad para la envolvente de la maniobra
Vvec = linspace(40, 250, 300);
n_max_man = zeros(size(Vvec));
n_min_man = zeros(size(Vvec));

for i = 1:length(Vvec)
    Vi = Vvec(i);
    qi = 0.5 * rho * Vi^2;
    CLi = (W ./ (qi * S)) .* (curv .* (Vi^2 / (g * R)) + cos(phi));
    ni = (qi * S .* CLi) / W;
    n_max_man(i) = max(ni);
    n_min_man(i) = min(ni);
end

%% Hito 5: Velocidades mínimas aerodinámicas 
% Calculamos si existe velocidad mínima en AB
termino_AB = (rho * g * S * R / (2 * W)) * CLmax - 1;
if termino_AB > 0
    V_min_AB = sqrt((g * R) / sqrt(termino_AB));
else
    V_min_AB = NaN; % No es viable físicamente
end

% Calculamos si existe velocidad mínima en BC
termino_BC = (rho * g * S * R / (2 * W)) * abs(CLmin) - 1;
if termino_BC > 0
    V_min_BC = sqrt((g * R) / sqrt(termino_BC));
else
    V_min_BC = NaN;
end

%% Hito 6: Empuje requerido y potencia de exceso 
CD = CD0 + k * CL.^2;
D = q * S .* CD;
sin_gamma = abs(sin(phi)); 
T_req = D + W .* sin_gamma;
T_req_max = max(T_req);
Ps = V * (T_disp - T_req) / W; % Potencia de exceso específica

%% IMPRESIÓN DE RESULTADOS

fprintf('\n--- RESULTADOS CLAVE PARA EL INFORME (V=%d m/s, R=%d m) ---\n', V, R);
fprintf('CL max requerido = %.3f\n', max(CL));
fprintf('CL min requerido = %.3f\n', min(CL));
fprintf('Factor de carga (n) max = %.3f g\n', max(n));
fprintf('Factor de carga (n) min = %.3f g\n', min(n));
fprintf('Empuje max requerido = %.1f N\n', T_req_max);
fprintf('V_min aerodinamica tramo AB = %.1f m/s\n', V_min_AB);
fprintf('V_min aerodinamica tramo BC = %.1f m/s\n', V_min_BC);

%% GRÁFICAS REQUERIDAS PARA EL ENTREGABLE 

% Trayectoria coloreada según Factor de Carga (n) 
figure('Name', 'Trayectoria de la maniobra')
scatter(x, z, 15, n, 'filled')
colorbar
colormap(jet);
title('Trayectoria de la Maniobra "S" coloreada por n')
xlabel('Posición X [m]')
ylabel('Posición Z [m]')
axis equal
grid on
hold on
plot(x(1), z(1), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 8);
plot(x(500), z(500), 'bs', 'MarkerFaceColor', 'b', 'MarkerSize', 8);
plot(x(end), z(end), 'g^', 'MarkerFaceColor', 'g', 'MarkerSize', 8);
text(x(1)+20, z(1)-40, 'A', 'Color', 'r', 'FontWeight', 'bold');
text(x(500)+20, z(500)+40, 'B', 'Color', 'b', 'FontWeight', 'bold');
text(x(end)+20, z(end)+40, 'C', 'Color', [0 0.6 0], 'FontWeight', 'bold');

% Evolución temporal de CL 
figure('Name', 'Coeficiente de Sustentacion')
plot(phi, CL, 'LineWidth', 1.5, 'Color', 'b') 
hold on
yline(CLmax, '--r', 'CL max', 'LineWidth', 1.5, 'DisplayName', 'Límite Pérdida +');
yline(CLmin, '--r', 'CL min', 'LineWidth', 1.5, 'DisplayName', 'Límite Pérdida -');
xline(pi, '--k', 'Punto B', 'HandleVisibility','off');
grid on
xlabel('\phi [rad]')
ylabel('C_L')
title('Evolución del Coeficiente de Sustentación')
legend('Location','best')

% Evolución del Factor de Carga (n)
figure('Name', 'Factor de Carga')
plot(phi, n, 'LineWidth', 1.5, 'Color', 'b', 'DisplayName', 'n requerido')
hold on;
yline(n_max, '--r', 'LineWidth', 1.5, 'DisplayName', 'Límite Estructural +')
yline(n_min, '--r', 'LineWidth', 1.5, 'DisplayName', 'Límite Estructural -')
xline(pi, '--k', 'Punto B', 'HandleVisibility','off');
% Añadimos la sombra si excede el límite
if any(n < n_min)
    m = n < n_min;
    fill([phi(m), fliplr(phi(m))], [n(m), n_min*ones(1,sum(m))], 'm', 'FaceAlpha', 0.25, 'EdgeColor', 'none', 'DisplayName', 'Exceso Límite');
end
grid on
xlabel('\phi [rad]')
ylabel('n [g]')
title('Evolución del Factor de Carga (n)')
legend('Location','best')

% Empuje Requerido
figure('Name', 'Empuje Requerido')
plot(phi, T_req, 'LineWidth', 1.5, 'Color', 'k', 'DisplayName', 'Empuje Requerido')
hold on;
yline(T_disp, '--r', 'LineWidth', 1.5, 'DisplayName', 'Empuje Máx Disponible (TFE731)')
xline(pi, '--k', 'Punto B', 'HandleVisibility','off');
% Añadimos la sombra de déficit de empuje
if any(T_req > T_disp)
    m = T_req > T_disp;
    fill([phi(m), fliplr(phi(m))], [T_req(m), T_disp*ones(1,sum(m))], 'r', 'FaceAlpha', 0.25, 'EdgeColor', 'none', 'DisplayName', 'Déficit de Empuje');
end
grid on
xlabel('\phi [rad]')
ylabel('Empuje [N]');
title('Empuje Requerido a lo largo de la maniobra')
legend('Location','best')
