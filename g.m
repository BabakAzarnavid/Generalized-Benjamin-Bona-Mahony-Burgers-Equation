function [p] = g(X,t,op)
%UNTITLED3 Summary of this function goes here
%   Detailed explanation goes here
global ExampleNo
[d1,d2]=size(X);
x=X(:,1);
y=X(:,2);
if d2~=2
    disp('error in dimension in f(x)');
    return;
end
switch ExampleNo
    case 'ex1'
        switch op
            case '1'
                p = (3+2*t-2*(t.^2).*cos(x+y)).*sin(x+y)+2*t.*cos(x+y);
            case'x'
                p = (2*t.^2.*sin(x+y)).*sin(x+y)+(3+2*t-2*(t.^2).*cos(x+y)).*cos(x+y)-2*t.*sin(x+y);
            case 'y'
                p = (2*t.^2.*sin(x+y)).*sin(x+y)+(3+2*t-2*(t.^2).*cos(x+y)).*cos(x+y)-2*t.*sin(x+y);
            case 'L'
                p = 2*(4*(t.^2).*cos(x+y)).*sin(x+y)+2*(2*(t.^2).*sin(x+y)).*cos(x+y)...
                    -2*(3+2*t-2*(t.^2).*cos(x+y)).*sin(x+y)-4*t.*cos(x+y);
        end
    case 'ex2'
        switch op
            case '1'
                p = -exp(x+y)-2*(t.^2).*exp(2*x+2*y);
            case 'x'
                p= -exp(x+y)-4*(t.^2).*exp(2*x+2*y);
            case 'y'
                p= -exp(x+y)-4*(t.^2).*exp(2*x+2*y);
            case 'L'
                p=-2*exp(x+y)-16*(t.^2).*exp(2*x+2*y);
        end
        
end

