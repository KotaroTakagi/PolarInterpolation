function CD = CDInterpolant(alpha,alpha0,pp,CD0,B1,B2,BC)
CD = zeros(size(alpha));
alpha = wrapToPi(alpha - alpha0) + alpha0;
alpha_edge = [pp.breaks(1),pp.breaks(end)];
inside = (alpha >= alpha_edge(1)) & (alpha <= alpha_edge(2));
wrench = ppval(pp,alpha(inside));
CD(inside) = wrench(2,:);
larger = (alpha > alpha_edge(2));
CD(larger) = CDextrapolant(alpha(larger)-alpha0,CD0,B1(2),B2(2),BC(2));
smaller = (alpha < alpha_edge(1));
CD(smaller) = CDextrapolant(alpha(smaller)-alpha0,CD0,B1(1),B2(1),BC(1));
end