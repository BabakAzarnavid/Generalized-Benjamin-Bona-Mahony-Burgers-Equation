%%
% We consider a Benjamin–Bona–Mahony–Burgers equation
% with Dirichlet boundary conditions on the unit square.
%%
clc
clear
global Nti t_F ExampleNo
disp('------------- Results --------------------')
% Example 1 
ExampleNo = 'ex1';
Nti=10; t_F= 1;
disp('-------------------------------------------------------')
disp('D-RBF-PU method strats ...')
disp('WeithType = Smooth, RBFtype = r^k log r, (k = 4,6,8), BC = Dirichlet')
MethodType = 'Direct';
WeightType = 'Smooth';
BoundaryType = 'Dirichlet';
PointType = 'halton';
RBFtype = 'tp';
pVec = [3 5 7];
[N,InfErr,Orders,SetupTime,SolveTime,nz_percent] = ...
    PDEsolver(MethodType,WeightType,BoundaryType,PointType,RBFtype,pVec);
Outputs(N,InfErr,Orders,SetupTime,SolveTime,nz_percent,MethodType,...
    WeightType,BoundaryType,RBFtype,pVec)

disp('-------------------------------------------------------')
disp('C-RBF-PU method strats ...')
disp('WeithType = Smooth, RBFtype = r^k log r, (k = 4,6,8), BC = Dirichlet')
MethodType = 'Classic';
WeightType = 'Smooth';
BoundaryType = 'Dirichlet';
PointType = 'halton';
RBFtype = 'tp';
pVec = [3 5 7];
[N,InfErr,Orders,SetupTime,SolveTime,nz_percent] = ...
    PDEsolver(MethodType,WeightType,BoundaryType,PointType,RBFtype,pVec);
Outputs(N,InfErr,Orders,SetupTime,SolveTime,nz_percent,MethodType,...
    WeightType,BoundaryType,RBFtype,pVec)

disp('-------------------------------------------------------')
disp('D-RBF-PU method strats ...')
disp('WeithType = Smooth, RBFtype = r^b, (b = 3,5,7), BC = Dirichlet')
MethodType = 'Direct';
WeightType = 'Smooth';
BoundaryType = 'Dirichlet';
PointType = 'halton';
RBFtype = 'p';
pVec = [3 5 7];
[N,InfErr,Orders,SetupTime,SolveTime,nz_percent] = ...
    PDEsolver(MethodType,WeightType,BoundaryType,PointType,RBFtype,pVec);
Outputs(N,InfErr,Orders,SetupTime,SolveTime,nz_percent,MethodType,...
    WeightType,BoundaryType,RBFtype,pVec)
disp('-------------------------------------------------------')
disp('C-RBF-PU method strats ...')
disp('WeithType = Smooth, RBFtype = r^b, (b = 3,5,7), BC = Dirichlet')
MethodType = 'Classic';
WeightType = 'Smooth';
BoundaryType = 'Dirichlet';
PointType = 'halton';
RBFtype = 'p';
pVec = [3 5 7];
[N,InfErr,Orders,SetupTime,SolveTime,nz_percent] = ...
    PDEsolver(MethodType,WeightType,BoundaryType,PointType,RBFtype,pVec);
Outputs(N,InfErr,Orders,SetupTime,SolveTime,nz_percent,MethodType,...
    WeightType,BoundaryType,RBFtype,pVec)

disp('-------------------------------------------------------')
disp('D-RBF-PU method strats ...')
disp('WeithType = Constant-generated, RBFtype = r^k log r (k = 4,6,8), BC = Dirichlet')
MethodType = 'Direct';
WeightType = 'ConstGen';
BoundaryType = 'Dirichlet';
PointType = 'halton';
RBFtype = 'tp';
pVec = [3 5 7];
[N,InfErr,Orders,SetupTime,SolveTime,nz_percent] = ...
    PDEsolver(MethodType,WeightType,BoundaryType,PointType,RBFtype,pVec);
Outputs(N,InfErr,Orders,SetupTime,SolveTime,nz_percent,MethodType,...
    WeightType,BoundaryType,RBFtype,pVec)

disp('-------------------------------------------------------')
disp('D-RBF-PU method strats ...')
disp('WeithType = Constant-generated, RBFtype = r^b, (b = 3,5,7), BC = Dirichlet')
MethodType = 'Direct';
WeightType = 'ConstGen';
BoundaryType = 'Dirichlet';
PointType = 'halton';
RBFtype = 'p';
pVec = [3 5 7];
[N,InfErr,Orders,SetupTime,SolveTime,nz_percent] = ...
    PDEsolver(MethodType,WeightType,BoundaryType,PointType,RBFtype,pVec);
Outputs(N,InfErr,Orders,SetupTime,SolveTime,nz_percent,MethodType,...
    WeightType,BoundaryType,RBFtype,pVec)

