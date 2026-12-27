function Cm = CmInterpolant(alpha,alpha0,pp,CC,A1,A2,B1,B2,BC,CD0)
    Cm = zeros(size(alpha));
    alpha = wrapToPi(alpha - alpha0) + alpha0;
    alpha_edge = [pp.breaks(1),pp.breaks(end)];
    inside = (alpha >= alpha_edge(1)) & (alpha <= alpha_edge(2));
    wrench = ppval(pp,alpha(inside));
    Cm(inside) = wrench(3,:);
    smaller = (alpha < alpha_edge(1));
    Cm(smaller) = -calc_CN(alpha(smaller),alpha0,A1(1),A2(1),B1(1),B2(1),BC(1),CD0).*...
        (CPextrapolant(alpha(smaller),CC(1))-0.25);
    larger = (alpha > alpha_edge(2));
    Cm(larger) = -calc_CN(alpha(larger),alpha0,A1(2),A2(2),B1(2),B2(2),BC(2),CD0) .* ...
        (CPextrapolant(alpha(larger),CC(2)) - 0.25);
end

function CN = calc_CN(alpha,alpha0,A1,A2,B1,B2,BC,CD0)
CL = CLextrapolant(alpha-alpha0,A1,A2);
CD = CDextrapolant(alpha-alpha0,CD0,B1,B2,BC);
CN = CL.*cos(alpha) + CD.*sin(alpha);
end