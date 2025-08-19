function [N,InfErr,Orders,SetupTime,SolveTime,nz_percent] = ...
    PDEsolver(MethodType,weightType,BoundaryType,PointType,RBFtype,pVec)
% This function solves the PDE using both D-RBF-PU methods.
%   It works for the Benjamin–Bona–Mahony–Burgers equation with
%   Dirichlet boundary conditions.
%
% Inputs:
%   MethodType: Direct-PBF-PU or Classic-RBF-PU
%   weightType: Smooth or Constant-generated
%   BoundaryType: Dirichlet (on bottom and top)
%   PointType: grid or Halton
%   RBFtype: powers or tps (PHS kernels)
% Outputs:
%   N: number of points (vector)
%   InfErr: the computed norm-infinity errors
%   Order: computational convergence orders
%   SetupTime: the cpu times for setting up the final system
%   SolveTime: the cpu times for solving the final system
%
global RBFinfo WeightType
global Nti t_F

RBFinfo.type = RBFtype;
WeightType = weightType;
switch MethodType
    case 'Direct'
        CallFun = @(x,y,z,w,s) RBF_PU_MAT(x,y,z,w,MethodType,s);
    case 'Classic'
        CallFun = @(x,y,z,w,s) RBF_PU_MAT(x,y,z,w,MethodType,s);
end
nlevel = 6;
for p = 1:length(pVec)
    if strcmp(RBFinfo.type, 'tp')
        RBFinfo.par = 1+pVec(p);
        RBFinfo.poly = RBFinfo.par/2+1;
    else
        RBFinfo.par = 2+pVec(p);
        RBFinfo.poly = ceil(RBFinfo.par/2);
    end
    h = 0.2;
    for k = 1:nlevel
        hh(k) = h;
        %%For For a convex domain
        [X,XI,XB,Xb,Xt,Xl,Xr] = PointsInSquare(0,1,0,1,h,PointType);
        hc = 6*h;
                %%For For a non-convex domain
                %[X,XI,XB] = Points_n_con(0,1,0,1,h,PointType);
              % hc = 5*h;
        N(k)=size(X,1);
        % patch centers (grid points):
        rho = hc;
        nc = ceil(sqrt(N(k)/16));
        x = linspace(2*h,1-2*h,nc);
        [x,y] = meshgrid(x,x);
        Xc = [x(:) y(:)];
        %%%%%time
        ta = t_F/Nti;
        %%%%%%
        tic
        [C_I]=CallFun(XI,X,Xc,rho,'1');
        [C_G]=CallFun(XI,X,Xc,rho,'G');
        [C_L]=CallFun(XI,X,Xc,rho,'L');
        if strcmp(BoundaryType,'Dirichlet') % % Dirichlet BC
            [C_B] = CallFun(XB,X,Xc,rho,'1');
            %A = [C_I-(1+ta)*C_L;C_B];
 A = [C_I-C_L;C_B];
            [L, U, P]= lu(A);
            Inv_A = U\(L\P)*eye(N(k));
            U1(:,1) = [ExactFunc(XI,0,'1');ExactFunc(XB,0,'1')];
            for j=1:Nti

RI = (C_I-(1-ta)*C_L)*U1(:,j)+ta*g(XI,(j-1)*ta,'1')-ta*C_G*U1(:,j)+ta*C_I*U1(:,j).*C_G*U1(:,j);
                RB = ExactFunc(XB,(j)*ta,'1');
                U1(:,j+1) = Inv_A*[RI;RB];
                U1(:,j) = U1(:,j+1);
            end
        end
        SetupTime(k,p) = toc;  % setup time
        tic
        SolveTime(k,p) = toc;  % solving time
        InfErr(k,p) = norm(U1(:,j+1)-ExactFunc(X,j*ta,'1'))./norm(ExactFunc(X,j*ta,'1'));
        nz_percent(k,p) = nnz(A)/prod(size(A))*100;
        clear U1 RI RB C_L C_I C_G
        h = h/sqrt(2.3);  % point refinement
    end
    % computational orders using a linear curve fitting to errors
    a = polyfit(log(sqrt(N')),log(InfErr(:,p)),1);
    Orders(p) = -a(1);
end




