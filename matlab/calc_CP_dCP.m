function [CP,dCP] = calc_CP_dCP(a,CL,CD,Cm,dCL,dCD,dCm)
    CN = calc_CN(a,CL,CD);
    CP = 0.25 -Cm / CN;
    dCN = calc_dCN(a,CL,CD,dCL,dCD);
    dCP = (Cm*dCN - dCm*CN)/(CN^2);

end

function CN = calc_CN(alpha,CL,CD)
    CN = CL*cos(alpha) + CD*sin(alpha);
end

function dCN = calc_dCN(alpha,CL,CD,dCL,dCD)
    dCN = CD*cos(alpha) - CL*sin(alpha) + calc_CN(alpha,dCL,dCD);
end

