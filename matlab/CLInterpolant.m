function CL = CLInterpolant(alpha,alpha0,pp,A1,A2)
CL = zeros(size(alpha));
alpha = wrapToPi(alpha - alpha0) + alpha0;
alpha_edge = [pp.breaks(1),pp.breaks(end)];
inside = (alpha >= alpha_edge(1)) & (alpha <= alpha_edge(2));
wrench = ppval(pp,alpha(inside));
CL(inside) = wrench(1,:);
larger = (alpha > alpha_edge(2));
CL(larger) = CLextrapolant(alpha(larger)-alpha0,A1(2),A2(2));
smaller = (alpha < alpha_edge(1));
CL(smaller) = CLextrapolant(alpha(smaller)-alpha0,A1(1),A2(1));
end