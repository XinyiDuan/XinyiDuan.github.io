function plotxk(xk)        
global glv
    myfig;
    t = xk(:,end);
    subplot(231), plot(t, xk(:,1:3)/glv.min); xygo('phi'); legend('phiE','phiN','phiU');
    subplot(232), plot(t, xk(:,7:9)/glv.dph); xygo('eb');   legend('ebx','edy','edz');
    subplot(233), plot(t, xk(:,10:12)/glv.ug); xygo('db');  legend('dbx','dby','dbz');
    subplot(234), plot(t, xk(:,13:15)/glv.ppm); xygo('dk_f / ppm'); legend('k_{fx}','k_{fy}','k_{fz}');
    subplot(235), plot(t, xk(:,16:18)/glv.dph); xygo('dk_1 / ( \circ )/h');  legend('dk_{1x}','dk_{1y}','dk_{1z}');
    subplot(236), plot(t, xk(:,19:21)/glv.deg); xygo('\phi_0 / \circ');  legend('\phi_{x0}','\phi_{y0}','\phi_{z0}');
end