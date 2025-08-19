function [XA,XI,XB] = Points_n_con(a,b,c,d,h,ptype)
% This function constructs a non-convex domain
switch ptype
    case 'halton'
        N  = floor(((b-a)/h)*((d-c)/h));
        HaltonPoints = Halton(N,-1,1,-1,1);
        X = HaltonPoints(:,1);
        Y = HaltonPoints(:,2);
    case 'grid'
        N1 = ceil((b-a)/h);  N2 = ceil((d-c)/h);
        yh=-1:2/N1:1;
        yv=-1:2/N2:1;
        [X, Y] = meshgrid(yh',yv');
end
X = X(:);
Y = Y(:);
[Theta,R] = cart2pol(X,Y);
%R0 =(.55 + .25*(sin(4*Theta).^2+sin(6*Theta)));
R0= (sin(4*Theta).*sin(4*Theta)+cos(4*Theta).*cos(4*Theta));
ind = R<R0-h/8;
Xi = X(ind);
Yi = Y(ind);
XI = [((b-a)/2)*Xi+(b+a)/2,((d-c)/2)*Yi+(d+c)/2];
Theta = (0:h:2*pi)';
%R = (.55 + .25*(sin(4*Theta).^2+sin(6*Theta)));
R=(sin(4*Theta).*sin(4*Theta)+cos(4*Theta).*cos(4*Theta));
Xi = ((b-a)/2)*R.*cos(Theta)+(b+a)/2;
Yi = ((d-c)/2)*R.*sin(Theta)+(d+c)/2;
%         Boundary points
XB = [Xi,Yi];
XA = [XI;XB];

function Points = Halton(N,a,b,c,e,d)
switch nargin
    case 0
        N = 1000;
        d = 2;
        a = 0; b = 1; c=0; e=0;
    case 1
        d = 2;
        a = 0; b = 1; c=0; e=1;
    case 5
        d=2;
end
p = haltonset(d,'Skip',1e3,'Leap',1e2);
X = net(p,N);
x=(b-a)*X(:,1)+a;
y=(c-e)*X(:,2)+e;
Points = [x,y];



