function CP = CPextrapolant(alpha, CC)
arguments
    alpha double
    CC
end
CP = zeros(size(alpha));
if isempty(alpha)
    return;
end
alpha = abs(alpha) - pi/2;
sgn_alpha = alpha >= 0;
CP(sgn_alpha) = 0.5;
CP(~sgn_alpha) = cubic_interpolant(alpha(~sgn_alpha),CC.a,CC.b);
end

function CP = cubic_interpolant(alpha,a,b)
CP = (a*alpha+b).*(alpha.^2)+0.5;
end