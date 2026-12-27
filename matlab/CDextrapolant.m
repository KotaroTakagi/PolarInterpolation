function CDex = CDextrapolant(alpha_eff,CD0,B1,B2,BC)
arguments
    alpha_eff double 
    CD0 (1,1) double {mustBeNonnegative}
    B1(1,1) double
    B2(1,1) double
    BC
end
CDex = zeros(size(alpha_eff));
if isempty(alpha_eff)
    return;
end
sgn_panel_alpha = (alpha_eff <= -pi/2) | (alpha_eff >= pi/2);
CDex(sgn_panel_alpha) = (B1-CD0)*sin(alpha_eff(sgn_panel_alpha)).^2+CD0;
corner_alpha = (BC.alpha_th <= alpha_eff)&(alpha_eff < pi/2);
CDex(corner_alpha) = corner_interpolant(alpha_eff(corner_alpha) - BC.alpha_th,BC.coeff);
viterna_alpha = (-pi/2 < alpha_eff) & (alpha_eff < BC.alpha_th);
CDex(viterna_alpha) = B1*sin(alpha_eff(viterna_alpha)).^2 + B2*cos(alpha_eff(viterna_alpha));
end

function Cd = corner_interpolant(alpha,coeff)
    Cd = ((coeff(1)*alpha + coeff(2)).*alpha + coeff(3)).*alpha + coeff(4);
end