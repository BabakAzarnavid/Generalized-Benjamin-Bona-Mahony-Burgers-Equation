function wo = PUweightop(X,Xc,xc,del,op)
% This function computes the Shepard weights and its derivatives at X (localted at
% a patch with radius del and center xc). But all patch with centers Xc are contributed
% Inouts:
%   X: evaluation points
%   Xc: contributed patches
%   xc: the center of that patch containing X
%   del: patch radii
% Outputs:
%   wo: weight vector
%
x0 = DiffMat(X(:,1),xc(:,1)); y0 = DiffMat(X(:,2),xc(:,2));
x = DiffMat(X(:,1),Xc(:,1)); y = DiffMat(X(:,2),Xc(:,2));
r0 = DistMat(X,xc)/del; r = DistMat(X,Xc)/del;
p0 = max(1-r0,0).^4.*(4*r0+1);
p = max(1-r,0).^4.*(4*r+1);
%weight functions
w0 = p0./sum(p,2);
%Derivatives of weight functions
p0x = -20*(max(1-r0,0)).^3.*x0;
px = -20*(max(1-r,0)).^3.*x;
p0y = -20*(max(1-r0,0)).^3.*y0;
py = -20*(max(1-r,0)).^3.*y;
p0L = -20*(max(1-r0,0)).^2.*(5*r0-2);
pL = -20*(max(1-r,0)).^2.*(5*r-2);
switch op
    case '1'
        wo = w0;
    case 'x'
        wo = (p0x.*sum(p,2)-sum(px,2).*p0)./(sum(p,2).^2);
    case 'y'
        wo = (p0y.*sum(p,2)-sum(py,2).*p0)./(sum(p,2).^2);
    case 'G'
        wo = ((p0x+p0y).*sum(p,2)-(sum(px,2)+sum(py,2)).*p0)./(sum(p,2).^2);
    case 'L'
        wo = (p0L.*sum(p,2)-p0.*sum(pL,2))./(sum(p,2).^2)-...
            2*(p0x.*sum(px,2)+p0y.*sum(py,2))./(sum(p,2).^2)+...
            2*p0.*(sum(px,2).^2+sum(py,2).^2)./sum(p,2).^3;
end