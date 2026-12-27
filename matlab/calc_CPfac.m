function CPfac = calc_CPfac(alpha_edge,CPe,dCPe,sgn)
alpha_edge = abs(alpha_edge) - pi/2;
CPe = CPe-0.5;
a = (dCPe*alpha_edge-2*CPe)/(alpha_edge^3)*sgn;
b = (3*CPe-dCPe*alpha_edge)/(alpha_edge^2)*sgn;
CPfac.a = a;
CPfac.b = b;
end