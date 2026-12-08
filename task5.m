clear; clc; close all;

c0 = 0.4;
T  = 10.0;
dt_list = [0.2, 0.4, 0.8, 1.2, 1.6, 2.0];
colorList = lines(length(dt_list));

fig1 = figure('Position',[100,100,1100,450]);

subplot(1,2,1); hold on;
for idx = 1:length(dt_list)
    dt = dt_list(idx);
    [t, Cn, En] = simulate_stage3(c0, T, dt);
    C_exact = exact_sol(t, c0);
    max_err = max(abs(Cn - C_exact));
    fprintf('dt = %.2f, maximum point‑wise absolute error = %.4e\n', dt, max_err);
    plot(t, Cn, 'Color',colorList(idx,:), 'LineWidth',1.8,...
        'DisplayName',sprintf('RK4, $\\Delta t=%.2f$',dt));
end
[t_ref,~,~] = simulate_stage3(c0, T, min(dt_list));
C_exact_ref = exact_sol(t_ref, c0);
plot(t_ref, C_exact_ref, 'k--','LineWidth',2.0,...
    'DisplayName','Exact ODE solution');
hold off;
ax1 = gca;
ax1.FontSize = 14; ax1.LineWidth = 1.2;
ax1.XAxis.LineWidth =1.2; ax1.YAxis.LineWidth =1.2;
grid on; grid minor;
xlabel('$t$','Interpreter','latex','FontSize',16);
ylabel('$c(t)$','Interpreter','latex','FontSize',16);
title(sprintf('c(t) vs t, $c_0=%.1f$',c0),...
    'Interpreter','latex','FontSize',18);
legend('Location','best','Interpreter','latex','FontSize',13);

subplot(1,2,2); hold on;
for idx = 1:length(dt_list)
    dt = dt_list(idx);
    [t, Cn, ~] = simulate_stage3(c0, T, dt);
    C_exact = exact_sol(t, c0);
    abs_err = abs(Cn - C_exact);
    plot(t, abs_err, 'Color',colorList(idx,:), 'LineWidth',1.8,...
        'DisplayName',sprintf('$\\Delta t=%.2f$',dt));
end
hold off;
ax2 = gca;
ax2.FontSize =14; ax2.LineWidth =1.2;
ax2.XAxis.LineWidth=1.2; ax2.YAxis.LineWidth=1.2;
grid on; grid minor;
ylim([0, 0.12]);
xlabel('$t$','Interpreter','latex','FontSize',16);
ylabel('Absolute error $|C^n - c_{\mathrm{exact}}(t)|$','Interpreter','latex','FontSize',16);
title(sprintf('error',c0),...
    'Interpreter','latex','FontSize',18);
legend('Location','best','Interpreter','latex','FontSize',13);

print(fig1,'rk4_sol_error','-dpng','-r300');

fig2 = figure('Position',[150,150,800,500]); hold on;
for idx =1:length(dt_list)
    dt = dt_list(idx);
    [t, Cn, En] = simulate_stage3(c0, T, dt);
    plot(t, En, 'Color',colorList(idx,:), 'LineWidth',1.8,...
        'DisplayName',sprintf('$\\Delta t=%.2f$',dt));
end
hold off;
ax3 = gca;
ax3.FontSize =14; ax3.LineWidth =1.2;
ax3.XAxis.LineWidth=1.2; ax3.YAxis.LineWidth=1.2;
grid on; grid minor;
xlabel('$t$','Interpreter','latex','FontSize',16);
ylabel('Discrete energy $E^n$','Interpreter','latex','FontSize',16);
title(sprintf('Discrete energy for RK4, $c_0=%.1f$',c0),...
    'Interpreter','latex','FontSize',18);
legend('Location','best','Interpreter','latex','FontSize',13);

print(fig2,'rk4_energy','-dpng','-r300');

function out = f(c)
    out = c - c^3;
end

function Cnext = rk4_step(Cn, dt)
    k1 = f(Cn);
    k2 = f(Cn + 0.5 * dt * k1);
    k3 = f(Cn + 0.5 * dt * k2);
    k4 = f(Cn + dt * k3);
    Cnext = Cn + dt /6.0 * (k1 + 2*k2 + 2*k3 + k4);
end

function out = exact_sol(t, c0)
    out = (c0 * exp(t)) ./ sqrt(1 - c0^2 + c0^2 * exp(2*t));
end

function out = discrete_energy(C)
    out = 1.5 * (C.^2 - 1.0).^2;
end

function [t_arr, C_num, E_num] = simulate_stage3(c0, T, dt)
    Nsteps = floor(T / dt);
    t_arr = zeros(Nsteps +1, 1);
    C_num = zeros(Nsteps +1,1);
    E_num = zeros(Nsteps +1,1);
    C_num(1) = c0;
    t_arr(1) = 0.0;
    E_num(1) = discrete_energy(C_num(1));
    for n = 1:Nsteps
        C_num(n+1) = rk4_step(C_num(n), dt);
        t_arr(n+1) = n * dt;
        E_num(n+1) = discrete_energy(C_num(n+1));
    end
end