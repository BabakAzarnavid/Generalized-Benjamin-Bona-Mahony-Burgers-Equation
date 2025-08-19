clc
clear
close all
global RBFinfo WeightType
global Nti t_F ExampleNo
ExampleNo = 'ex1';
WeightType = 'Smooth';
BoundaryType = 'Dirichlet';
PointType = 'halton';
RBFtype = 'tp';
MethodType = 'Direct';
pVec = [3];
RBFinfo.type = RBFtype;
switch MethodType
    case 'Direct'
        CallFun = @(x,y,z,w,s) RBF_PU_MAT(x,y,z,w,MethodType,s);
    case 'Classic'
        CallFun = @(x,y,z,w,s) RBF_PU_MAT(x,y,z,w,MethodType,s);
end

RBFinfo.par = 1+pVec(1);
RBFinfo.poly = RBFinfo.par/2+2;
%%%%%time
Nti=10; t_F=1;
for k = 1:13
    ta = t_F/Nti;
    T = ceil(t_F/ta)+1;
    h=1/10;
    [X,XI,XB,Xb,Xt,Xl,Xr] = PointsInSquare(0,1,0,1,h,PointType);
    %     [X,XI,XB] = Points_n_con(0,1,0,1,h,PointType);
    N=size(X,1);
    % patch centers (grid points):
    hc = 4*h;
    rho = hc;
    nc = ceil(sqrt(N/16));
    x = linspace(2*h,1-2*h,nc);
    [x,y] = meshgrid(x,x);
    Xc = [x(:) y(:)];
    %%%%%%
    [C_L]=CallFun(XI,X,Xc,rho,'L');
    [C_G]=CallFun(XI,X,Xc,rho,'G');
    [C_I]=CallFun(XI,X,Xc,rho,'1');
    if strcmp(BoundaryType,'Dirichlet') % % Dirichlet BC
        [C_B] = CallFun(XB,X,Xc,rho,'1');
        A = [C_I-C_L;C_B];
        [L, U, P]= lu(A);
        Inv_A = U\(L\P)*eye(N);
        U1(:,1) = [ExactFunc(XI,0,'L');ExactFunc(XB,0,'1')];
        for j=1:T
            Ar = C_I+(ta-1)*C_L+ta*(-C_G+C_I*U1(:,j).*C_G);
            RI = Ar*U1(:,j)+ta*g(XI,(j-1)*ta,'1');
            RB = ExactFunc(XB,j*ta,'1');
            U1(:,j+1) = Inv_A*[RI;RB];
            U1(:,j) = U1(:,j+1);
        end
    end
    InfErr = norm(U1(:,j)-ExactFunc(X,(j-1)*ta,'1'))./norm(ExactFunc(X,(j-1)*ta,'1'));
    er_new(k,1) = Nti
    er_new(k,2) = InfErr
    Nti = 2*Nti;
end
cnvgs_rate = log(er_new(2:end,2)./er_new(1:end-1,2))./log(er_new(1:end-1,1)./er_new(2:end,1))




