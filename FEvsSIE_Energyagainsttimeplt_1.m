figure(1); clf;
figure(2); clf;
figure(3); clf;

epsilon = 0.01;
a = -2;
b = 4;
T = 10;

hs = [0.005, 0.01, 0.02];
dts = [0.0625, 0.125, 0.15, 0.25, 0.5, 0.6, 1, 2, 2.4];

pairs = [1,1;1,2;1,3;2,4;2,5;2,6;3,7;3,8;3,9];

for p = 1:size(pairs,1)
    i = pairs(p,1);
    k = pairs(p,2);

    h = hs(i);
    dt = dts(k);

    N = round((b-a)/h);
    M = round(T/dt);
    x = linspace(a,b,N+1);
    h = (b-a)/N;
    dt = T/M;
    t = linspace(0,T,M+1);

    c = 3*sqrt(2)*epsilon/2;
    q = @(x,t) 0.5*(1-tanh((x-c*t)/(2*sqrt(2)*epsilon)));
    u0 = q(x,0);
    uSIE = u0;
    uFE = u0; % ADDED

    r = epsilon^2*dt/h^2;
    e = ones(N-1,1);
    A = spdiags([-r*e, (1+2*r)*e, -r*e], [-1,0,1], N-1,N-1);

    UFE = zeros(M+1,N+1);
    UFE(1,:) = u0;
    maxErrorFE = zeros(M+1,1);
    maxErrorFE(1) = max(abs(u0-q(x,t(1))));

    USIE = zeros(M+1,N+1);
    USIE(1,:) = u0;
    maxErrorSIE = zeros(M+1,1);
    maxErrorSIE(1) = max(abs(u0-q(x,t(1))));

    for s = 1:M %Semi-implicit
        u1 = uSIE;
        rhs = (uSIE(2:end-1) + dt*(uSIE(2:end-1)-uSIE(2:end-1).^3))';

        u1(1) = q(a,t(s+1));
        u1(end) = q(b,t(s+1));
        rhs(1) = rhs(1) + r*u1(1);
        rhs(end) = rhs(end) + r*u1(end);

        u1(2:end-1) = (A \ rhs)';
        uSIE = u1;
        USIE(s+1,:) = uSIE;
        maxErrorSIE(s+1) = max(abs(uSIE-q(x,t(s+1))));
    end

    for s = 1:M %Forward
        u1 = uFE;
        u1(1) = q(a,t(s+1));
        u1(end) = q(b,t(s+1));

        for g = 2:length(x)-1
            uxx = (uFE(g-1) - 2*uFE(g) + uFE(g+1)) / h^2;
            rate = epsilon^2 * uxx + uFE(g) - uFE(g)^3;
            u1(g) = uFE(g) + dt * rate;
        end

        uFE = u1;
        UFE(s+1,:) = uFE; % ADDED
        maxErrorFE(s+1) = max(abs(uFE-q(x,t(s+1)))); % CORRECTED
    end

    uExact = q(x,T);
    
    figure(1);
    subplot(3,3,p)
    plot(x,uFE,'-',x,uSIE,'--',x,uExact,':', 'LineWidth',3);
    ylim([0,1])
    title(sprintf('dt = %g',dts(k)));
    set(gca, 'fontsize', 20)
    pbaspect([2.2 1 1])
    grid on;

    figure(2);
    subplot(3,3,p)
    plot(t,maxErrorFE,'-',t,maxErrorSIE,'--', 'LineWidth',3);
    ylim([0,5])
    xlim([0,10])
    title(sprintf('dt = %g',dts(k)));
    set(gca, 'fontsize', 20)
    pbaspect([2.2 1 1])
    grid on;

    % Forward Euler energy
    EFE = zeros(M+1,1);

    for n = 1:M+1
        ux = gradient(UFE(n,:),h);
        EFE(n) = trapz(x,0.5*epsilon^2*ux.^2 + 0.25*(UFE(n,:).^2-1).^2);
    end

    % Semi-implicit Euler energy
    ESIE = zeros(M+1,1);

    for n = 1:M+1
        ux = gradient(USIE(n,:),h);
        ESIE(n) = trapz(x,0.5*epsilon^2*ux.^2 + 0.25*(USIE(n,:).^2-1).^2);
    end

    tol = 1e-6;

    FE_energy_increases = sum(diff(EFE) > 0);
    SIE_energy_increases = sum(diff(ESIE) > 0);
    FE_overall_max_error = max(maxErrorFE);
    SIE_overall_max_error = max(maxErrorSIE);
    fprintf('h = %.4f, dt = %.4f | FE energy increases = %d | SIE energy increases = %d | FE max error = %.6e | SIE max error = %.6e\n', h, dt, FE_energy_increases, SIE_energy_increases, FE_overall_max_error, SIE_overall_max_error);


    figure(3);
    subplot(3,3,p);
    plot(t,EFE,'-',t,ESIE,'--','LineWidth',3);
    hold on
    incFE = diff(EFE);
    incSIE = diff(ESIE);
    scatter(t(find(incFE > tol)+1), EFE(find(incFE > tol)+1),'ro','filled');
    scatter(t(find(incSIE > tol)+1), ESIE(find(incSIE > tol)+1), 'bo','filled');
    xlim([0,10])
    ylim([0.8,1.2])
    title(sprintf('dt = %g',dts(k)));
    set(gca, "FontSize", 20)
    pbaspect([2.2 1 1])
    grid on;
end

figure(1);
sgtitle(sprintf('Forward Euler, Semi-implicit Euler and exact solution at T = %g',T), 'fontsize', 20);
xlabel('x');
set(gcf, 'Position', [100 100 1200 800]);
annotation('textbox', [0.05 0.72 0.08 0.08],'String', 'h = 0.005','EdgeColor', 'none','HorizontalAlignment', 'center', 'Rotation', 90, 'FontSize', 20);
annotation('textbox', [0.05 0.44 0.08 0.08], 'String', 'h = 0.01','EdgeColor', 'none','HorizontalAlignment', 'center', 'Rotation', 90, 'FontSize', 20);
annotation('textbox', [0.05 0.16 0.08 0.08], 'String', 'h = 0.02','EdgeColor', 'none','HorizontalAlignment', 'center', 'Rotation', 90, 'FontSize', 20);
annotation('textbox', [0.1 0.44 0.08 0.08], 'String', 'u','EdgeColor', 'none','HorizontalAlignment', 'center', 'Rotation', 90, 'FontSize', 20);
annotation('textbox', [0.4 0.01 0.2 0.04], 'String', 'x','EdgeColor', 'none','HorizontalAlignment', 'center', 'FontSize', 20);

figure(2);
sgtitle('Forward vs Semi-implicit Euler: maximum absolute error over time', 'fontsize', 20);
xlabel('Time');
set(gcf, 'Position', [100 100 1200 800]);
annotation('textbox', [0.05 0.72 0.08 0.08],'String', 'h = 0.005','EdgeColor', 'none','HorizontalAlignment', 'center', 'Rotation', 90, 'FontSize', 20);
annotation('textbox', [0.05 0.44 0.08 0.08], 'String', 'h = 0.01','EdgeColor', 'none','HorizontalAlignment', 'center', 'Rotation', 90, 'FontSize', 20);
annotation('textbox', [0.05 0.16 0.08 0.08], 'String', 'h = 0.02','EdgeColor', 'none','HorizontalAlignment', 'center', 'Rotation', 90, 'FontSize', 20);
annotation('textbox', [0.1 0.44 0.08 0.08], 'String', 'Max abs err','EdgeColor', 'none','HorizontalAlignment', 'center', 'Rotation', 90, 'FontSize', 20);
annotation('textbox', [0.4 0.01 0.2 0.04], 'String', 't','EdgeColor', 'none','HorizontalAlignment', 'center', 'FontSize', 20);



figure(3);
sgtitle('Discrete energy against time', 'fontsize', 20)
set(gcf, 'Position', [100 100 1200 800]);
annotation('textbox', [0.05 0.72 0.08 0.08],'String', 'h = 0.005','EdgeColor', 'none','HorizontalAlignment', 'center', 'Rotation', 90, 'FontSize', 20);
annotation('textbox', [0.05 0.44 0.08 0.08], 'String', 'h = 0.01','EdgeColor', 'none','HorizontalAlignment', 'center', 'Rotation', 90, 'FontSize', 20);
annotation('textbox', [0.05 0.16 0.08 0.08], 'String', 'h = 0.02','EdgeColor', 'none','HorizontalAlignment', 'center', 'Rotation', 90, 'FontSize', 20);
annotation('textbox', [0.1 0.44 0.08 0.08], 'String', 'E(U)','EdgeColor', 'none','HorizontalAlignment', 'center', 'Rotation', 90, 'FontSize', 20);
annotation('textbox', [0.4 0.01 0.2 0.04], 'String', 't','EdgeColor', 'none','HorizontalAlignment', 'center', 'FontSize', 20);

