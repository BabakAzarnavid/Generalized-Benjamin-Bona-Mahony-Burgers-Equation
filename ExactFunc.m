function u = ExactFunc(X,t,op)
% This function computes the exact's function, its Laplacian and
%   its first derivatives at set point X
% Inputs:
%    X: test points
%    op: operator
% Outputs:
% u: vector values
global ExampleNo
x = X(:,1);
y = X(:,2);
switch ExampleNo
    case 'ex1'   % exact's function
        switch op
            case('1') % the function itself
                u = t*sin(x+y);
            case('x') % its first derivative with respect to x
                u = t*cos(x+y);
            case('y') % its first derivative with respect to y
                u = t*cos(x+y);
            case('L') % its Laplacian
                u = -2*t*sin(x+y) ;
        end
    case 'ex2'  % a exp-form example
        switch op
            case('1') % the function itself
                u = t.*exp(x+y);
            case('x') % its first derivative with respect to x
                u = t.*exp(x+y);
            case('y') % its first derivative with respect to y
                u = t.*exp(x+y);
            case('L') % its Laplacian
                u = 2*t.*exp(x+y);
        end
end