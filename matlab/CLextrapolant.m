function CLex = CLextrapolant(alpha_eff, A1,A2)
    arguments
        alpha_eff double
        A1 (1,1) double
        A2 (1,1) double
    end
    CLex = zeros(size(alpha_eff));
    if isempty(alpha_eff)
        return;
    end
    sgn_panel_alpha = (alpha_eff <= -pi/2) | (alpha_eff >= pi/2);
    CLex(sgn_panel_alpha) = A1*sin(2*alpha_eff(sgn_panel_alpha));
    CLex(~sgn_panel_alpha) = viterna_ex_l(alpha_eff(~sgn_panel_alpha),A1,A2);
end

function Cl = viterna_ex_l(a,A1,A2)
    Cl = A1*sin(2*a)+A2*(cos(a).^2)./sin(a);
end