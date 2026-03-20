% ---- Inputs ----
M1    = input('Enter upstream Mach number: ');
delta = input('Enter deflection angle (degrees): ');
P1    = input('Enter initial Pressure (Pa): ');
T1    = input('Enter initial Temperature (K): ');
gamma = 7/5;

% ---- Check incident shock validity ----
delta_max1     = fminbnd(@(b) -beta_eqn_delta(b, M1, gamma), delta+1, 89.9);
delta_max_val1 = beta_eqn_delta(delta_max1, M1, gamma);
if delta >= delta_max_val1
    disp('ERROR: Incident shock is detached at these conditions.');
    disp(['Maximum deflection angle for M1 = ', num2str(M1), ...
          ' is ', num2str(delta_max_val1, '%.2f'), ' degrees.']);
    return;
end

% ---- Finding Beta1 ----
beta1 = fzero(@(b) beta_eqn(b, M1, delta, gamma), 45);

% ---- Incident Shock Calculations ----
M1n = M1 * sind(beta1);
M2n = sqrt((M1n^2 + 5) / (7*M1n^2 - 1));
M2  = M2n / sind(beta1 - delta);

% ---- Check reflected shock validity ----
delta_max2     = fminbnd(@(b) -beta_eqn_delta(b, M2, gamma), delta+1, 89.9);
delta_max_val2 = beta_eqn_delta(delta_max2, M2, gamma);
if delta >= delta_max_val2
    disp('ERROR: Reflected shock is detached.');
    disp(['Maximum deflection angle for M2 = ', num2str(M2, '%.3f'), ...
          ' is ', num2str(delta_max_val2, '%.2f'), ' degrees.']);
    return;
end

% ---- Finding Beta2 ----
beta2 = fzero(@(b) beta_eqn(b, M2, delta, gamma), 45);

% ---- Reflected Shock Calculations ----
M2n_ref = M2 * sind(beta2);
M3n     = sqrt((M2n_ref^2 + 5) / (7*M2n_ref^2 - 1));
M3      = M3n / sind(beta2 - delta);

% ---- Solve for Pressures ----
P2 = ((7*M1n^2 - 1) / 6) * P1;
P3 = ((7*M2n_ref^2 - 1) / 6) * P2;

% ---- Solve for Temperatures ----
T2 = (((7*M1n^2 - 1) * (M1n^2 + 5)) / (36*M1n^2)) * T1;
T3 = (((7*M2n_ref^2 - 1) * (M2n_ref^2 + 5)) / (36*M2n_ref^2)) * T2;

% ---- Display ----
disp(['beta1 = ', num2str(beta1, '%.3f'), ' degrees']);
disp(['beta2 = ', num2str(beta2, '%.3f'), ' degrees']);
disp(['M1 = ', num2str(M1, '%.3f')]);
disp(['M2 = ', num2str(M2, '%.3f')]);
disp(['M3 = ', num2str(M3, '%.3f')]);
disp(['P2 = ', num2str(P2, '%.3f'), ' Pa']);
disp(['P3 = ', num2str(P3, '%.3f'), ' Pa']);
disp(['T2 = ', num2str(T2, '%.3f'), ' K']);
disp(['T3 = ', num2str(T3, '%.3f'), ' K']);

% ================================================================
% ---- Plot Oblique Shock Diagram ----
% ================================================================
figure;
hold on;
axis equal;
axis off;

L         = 5;
Lw        = 7;
y_wall    = 0;
y_upper   = 3;
y_stream  = 1.5;
cx        = L;
cy        = y_wall;
wall_color = [0.6 0.6 0.6];

% ---- Walls ----
plot([0, cx],       [y_wall, y_wall],   '-',  'Color', wall_color, 'LineWidth', 2);
plot([cx, cx+2],    [cy, cy],           '--', 'Color', wall_color, 'LineWidth', 1.5);
plot([cx+2, cx+Lw], [cy, cy],           '-',  'Color', wall_color, 'LineWidth', 2);
plot([0, cx+Lw],    [y_upper, y_upper], '-',  'Color', wall_color, 'LineWidth', 2);

% ---- Wedge ----
plot([cx, cx + 2.5*cosd(delta)], [cy, cy + 2.5*sind(delta)], ...
     '-', 'Color', wall_color, 'LineWidth', 2);

% ---- Incident shock (corner to top wall) ----
t_upper = (y_upper - cy) / sind(beta1);
ix = cx + t_upper * cosd(beta1);
iy = y_upper;
plot([cx, ix], [cy, iy], 'r-', 'LineWidth', 2);

% ---- Top wall dashed reference (ix now defined) ----
plot([ix - 0.5, ix + 2], [iy, iy], '--', 'Color', wall_color, 'LineWidth', 1.5);

% ---- Incident shock crosses streamline ----
t_stream = (y_stream - cy) / sind(beta1);
sx = cx + t_stream * cosd(beta1);
sy = y_stream;

% ---- Incoming streamline ----
plot([0, sx], [y_stream, y_stream], 'b-', 'LineWidth', 1.5);

% ---- Reflected shock ----
ref_angle_abs = beta2 - delta;
Lr = 5;
plot([ix, ix + Lr*cosd(-ref_angle_abs)], ...
     [iy, iy + Lr*sind(-ref_angle_abs)], 'r-', 'LineWidth', 2);

% ---- Reflected shock crosses deflected streamline ----
t_ref     = (sy - iy + (ix - sx)*tand(delta)) / ...
            (-sind(ref_angle_abs) - cosd(ref_angle_abs)*tand(delta));
rx_stream = ix + t_ref * cosd(-ref_angle_abs);
ry_stream = sy + (rx_stream - sx)*tand(delta);

% ---- Deflected streamline (between shocks only) ----
plot([sx, rx_stream], [sy, ry_stream], 'b-', 'LineWidth', 1.5);

% ---- Post reflected streamline (horizontal) ----
plot([rx_stream, rx_stream + 2], [ry_stream, ry_stream], 'b-', 'LineWidth', 1.5);

% ---- Arrows ----
quiver(1, y_stream, 0.6, 0, 0, 'b', 'LineWidth', 1.5, 'MaxHeadSize', 2);
quiver(sx + 0.3*cosd(delta), sy + 0.3*sind(delta), ...
       0.4*cosd(delta), 0.4*sind(delta), 0, 'b', 'LineWidth', 1.5, 'MaxHeadSize', 2);
quiver(rx_stream + 0.2, ry_stream, 0.4, 0, 0, 'b', 'LineWidth', 1.5, 'MaxHeadSize', 2);

% ---- Arc radius ----
r_arc = 0.8;

% ---- Bottom corner: delta arc (inner) ----
arc_d1 = linspace(0, delta, 50);
plot(cx + r_arc*cosd(arc_d1), cy + r_arc*sind(arc_d1), 'y-', 'LineWidth', 1);
text(cx + r_arc*cosd(delta/2) + 0.05, cy + r_arc*sind(delta/2) + 0.05, ...
     '\delta', 'Color', 'yellow', 'FontSize', 12);

% ---- Bottom corner: beta1 arc (outer) ----
arc_b1 = linspace(0, beta1, 50);
plot(cx + r_arc*1.8*cosd(arc_b1), cy + r_arc*1.8*sind(arc_b1), 'y-', 'LineWidth', 1);
text(cx + 1.8*r_arc*cosd(beta1/2) + 0.05, cy + 1.8*r_arc*sind(beta1/2) + 0.05, ...
     '\beta_1', 'Color', 'yellow', 'FontSize', 12);

% ---- Top corner: delta arc (inner, downward) ----
arc_d2 = linspace(0, -delta, 50);
plot(ix + r_arc*cosd(arc_d2), iy + r_arc*sind(arc_d2), 'y-', 'LineWidth', 1);
text(ix + r_arc*cosd(-delta/2) + 0.1, iy + r_arc*sind(-delta/2) - 0.15, ...
     '\delta', 'Color', 'yellow', 'FontSize', 12);

% ---- Top corner: beta2 arc (outer, downward) ----
arc_b2 = linspace(0, -ref_angle_abs, 50);
plot(ix + r_arc*1.8*cosd(arc_b2), iy + r_arc*1.8*sind(arc_b2), 'y-', 'LineWidth', 1);
text(ix + 1.8*r_arc*cosd(-ref_angle_abs/2) + 0.1, ...
     iy + 1.8*r_arc*sind(-ref_angle_abs/2) - 0.15, ...
     '\beta_2', 'Color', 'yellow', 'FontSize', 12);

% ---- Property table below diagram ----
y_table = y_wall - 0.6;

text(1,             y_table,       'Region 1', 'Color', 'white', 'FontSize', 12, 'FontWeight', 'bold');
text(sx + 0.2,      y_table,       'Region 2', 'Color', 'white', 'FontSize', 12, 'FontWeight', 'bold');
text(rx_stream+0.2, y_table,       'Region 3', 'Color', 'white', 'FontSize', 12, 'FontWeight', 'bold');

text(1,             y_table - 0.5, ['M = ', num2str(M1, '%.2f')],        'Color', 'white', 'FontSize', 11);
text(sx + 0.2,      y_table - 0.5, ['M = ', num2str(M2, '%.2f')],        'Color', 'white', 'FontSize', 11);
text(rx_stream+0.2, y_table - 0.5, ['M = ', num2str(M3, '%.2f')],        'Color', 'white', 'FontSize', 11);

text(1,             y_table - 1.0, ['P = ', num2str(P1, '%.2f'), ' Pa'], 'Color', 'white', 'FontSize', 11);
text(sx + 0.2,      y_table - 1.0, ['P = ', num2str(P2, '%.2f'), ' Pa'], 'Color', 'white', 'FontSize', 11);
text(rx_stream+0.2, y_table - 1.0, ['P = ', num2str(P3, '%.2f'), ' Pa'], 'Color', 'white', 'FontSize', 11);

text(1,             y_table - 1.5, ['T = ', num2str(T1, '%.2f'), ' K'],  'Color', 'white', 'FontSize', 11);
text(sx + 0.2,      y_table - 1.5, ['T = ', num2str(T2, '%.2f'), ' K'],  'Color', 'white', 'FontSize', 11);
text(rx_stream+0.2, y_table - 1.5, ['T = ', num2str(T3, '%.2f'), ' K'],  'Color', 'white', 'FontSize', 11);

% ---- Formatting ----
set(gca, 'Color', 'black');
set(gcf, 'Color', 'black');
title('Oblique Shock Diagram', 'Color', 'white', 'FontSize', 14);
hold off;

% ================================================================
% ---- Functions (MUST be at the very bottom) ----
% ================================================================
function F = beta_eqn(beta, M1, delta, gamma)
    F = tand(delta) - 2*cotd(beta) * (M1^2*sind(beta)^2 - 1) / ...
        (M1^2*(gamma + cosd(2*beta)) + 2);
end

function delta_out = beta_eqn_delta(beta, M1, gamma)
    delta_out = atand(2*cotd(beta) * (M1^2*sind(beta)^2 - 1) / ...
                (M1^2*(gamma + cosd(2*beta)) + 2));
end

hold off;