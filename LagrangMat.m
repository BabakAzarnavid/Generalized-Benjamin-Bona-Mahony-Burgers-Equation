function [ps] = LagrangMat(Y,X,xc,rho,op,ScaleOrd)
% This function computes the Lagrange functions of interpolation
%  for polyharmonic splines (PHS) kernels by applying the scaling rule
% Inputs:
%   Y: evaluation points
%   X: trial points (centers)
%   xc: the center of stencil
%   rho: the size of stencil
%   op: operator
%   ScaleOrd: the scaling order of op
% Outputs:
%   ps: Lagrange matrix $\psi$ at Xe bases on X

% points are shifted and scaled
X = (X-xc)/rho;
Y = (Y-xc)/rho;

A = KerMat(X,X, '1');
P = PolyMat(X,'1');
np = size(P,2);
nx = size(X,1);

R = KerMat(Y,X,op);
S = PolyMat(Y,op);
U = [A P;P' zeros(np)]\[R';S'];

% re-scaling
ps = U(1:nx,:)/(rho^ScaleOrd);
