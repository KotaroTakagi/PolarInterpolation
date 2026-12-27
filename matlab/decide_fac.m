function [A1, A2, B1, B2,BC,CC] = decide_fac(alpha_range,alpha0,CDmax,CLbnd,CDbnd,CPe,dCPe)
    alpha_e_eff = alpha_range - alpha0;
    A1 = [0.5*CDmax,0.5*CDmax];
    A2 = [calcA2(CLbnd(1),CDmax,alpha_e_eff(1)),calcA2(CLbnd(2),CDmax,alpha_e_eff(2))];
    B1 = [CDmax,CDmax];
    B2 = [calcB2(CDbnd(1),CDmax,alpha_e_eff(1)),calcB2(CDbnd(2),CDmax,alpha_e_eff(2))];
    [alpha_th1,coeff1] = cd_bridge_critical(B1(1),B2(1));
    [alpha_th2,coeff2] = cd_bridge_critical(B1(2),B2(2));
    BC1.alpha_th = alpha_th1;
    BC1.coeff = coeff1;
    BC2.alpha_th = alpha_th2;
    BC2.coeff = coeff2;
    BC= [BC1,BC2];
    CC = [calc_CPfac(alpha_e_eff(1)+alpha0,CPe(1),-dCPe(1),1),calc_CPfac(alpha_e_eff(2)+alpha0,CPe(2),dCPe(2),1)];
end

function A2 = calcA2(CLe,CDmax,alpha_e_eff)
    A2 = (CLe -CDmax*sin(alpha_e_eff)*cos(alpha_e_eff))*sin(alpha_e_eff)/(cos(alpha_e_eff)^2);
end

function B2 = calcB2(CDe,CDmax,alpha_e_eff)
    B2 = (CDe -CDmax*(sin(alpha_e_eff).^2))/cos(alpha_e_eff);
end

function [x0, coeff] = cd_bridge_critical(B1, B2)
% Viterna CD: Cd(th) = B1*sin(th)^2 + B2*cos(th)
% 臨界条件: h * dy0 - 3 * (y1 - y0) = 0  (h = pi/2 - x0)
x1  = pi / 2;
y1  = B1;
dy1 = 0;

if B2 > 0
    f = @(h) h * (B1 * sin(2*h) - B2 * cos(h)) ...
        - 3 * (B1 * sin(h)^2 - B2 * sin(h));
    h_guess = max(2 * B2 / B1, 1e-3);
    h = fzero(f, h_guess);
else
    % B2 <= 0 のときは元々オーバーシュートしないので固定幅でOK
    h = deg2rad(5);
end

x0 = x1 - h;

y0  = B1 * sin(x0)^2 + B2 * cos(x0);
dy0 = B1 * sin(2*x0) - B2 * sin(x0);
s   = (y1 - y0) / h;

% p(t) = ((a*t + b)*t + c)*t + d,  t = th - x0 (rad)
a = (dy0 + dy1 - 2 * s) / h^2;
b = (3 * s - 2 * dy0 - dy1) / h;
c = dy0;
d = y0;

coeff  = [a, b, c, d];
end

