function [C] = RBF_PU_MAT(Y,X,Xc,rho,MethodType,op)
% This function produces the C matrice in equation
% Inputs:
%   Y: test points
%   X: trial points
%   Xc: patch centers
%   rho: patch sizes
%   op: operator
% Outputs:
%   C: the standard differentiation matrix
global WeightType % PU weight type: Smooth or Constant-generated
N = size(X,1); Ne = size(Y,1); Nc = size(Xc,1);  % sizes ...
C = spalloc(Ne,N,0);                % initial allocation
ScaleOrd = ScalingOrder (op);       % scaling order of the operator
IndX = PointsInPatch(X,Xc,rho);     % indices of trial points in each patch
IndY = PointsInPatch(Y,Xc,rho);     % indices of test points in each patch
IndXc = PointsInPatch(Xc,Xc,2*rho); % indices of patch centers in each patch
switch MethodType
    case 'Direct'
        switch WeightType
            case 'Smooth'
                for j=1:Nc
                    % xc: patch center number j
                    xc = Xc(j,:);
                    % Xj: all trial points in patch j
                    ind = IndX{j}; inde = IndY{j}; indc = IndXc{j};
                    Xj = X(ind,:); Nind = length(ind);
                    % Yj: all test points in patch j
                    Yj = Y(inde,:);
                    if isempty(inde)==0
                        % w: PU weights at test points
                        w = PUweightop(Yj,Xc(indc,:),xc,rho,'1');
                        % c: weight matrices (Lagrance functions at Yj)
                        [c] = LagrangMat(Yj,Xj,xc,rho,op,ScaleOrd);
                        % inserting weights into global matrices and updating
                        C(inde,ind) = C(inde,ind) + repmat(w,1,Nind).*c';
                    end
                end
            case 'ConstGen'
                for j=1:Nc
                    % xc: patch center number j
                    xc = Xc(j,:);
                    % Xj: all trial points in patch j
                    indP = IndX{j}; inde0 = IndY{j}; indc = IndXc{j};
                    Xj = X(indP,:);
                    % finding indices of test points in which xc is their closest center
                    Yj0 = Y(inde0,:);
                    D = DistMat(Yj0,Xc(indc,:));
                    [Dmin,Dind] = min(D,[],2); % find minimum distances
                    inde = (Dind == 1);
                    indx = inde0(inde); % going from local to global indices
                    
                    if ~isempty(inde)
                        % test points in tile j
                        Yj = Yj0(inde,:);
                        % c: weight matrice (Lagrance functions at Yj)
                        [c] = LagrangMat(Yj,Xj,xc,rho,op,ScaleOrd);
                        % inserting weights into global matrices
                        C(indx,indP) = c';
                    end
                end
        end
    case 'Classic'
        switch WeightType
            case 'Smooth'
                for j=1:Nc
                    % xc: patch center number j
                    xc = Xc(j,:);
                    % Xj: all trial points in patch j
                    ind = IndX{j}; inde = IndY{j}; indc = IndXc{j};
                    Xj = X(ind,:); Nind = length(ind);
                    % Yj: all test points in patch j
                    Yj = Y(inde,:);
                    if isempty(inde)==0
                        % wop: PU weights and its derivatives at test points
                        w = PUweightop(Yj,Xc(indc,:),xc,rho,'1');
                        wx = PUweightop(Yj,Xc(indc,:),xc,rho,'x');
                        wy = PUweightop(Yj,Xc(indc,:),xc,rho,'y');
                        wL = PUweightop(Yj,Xc(indc,:),xc,rho,'L');
                        % cop: weight matrices(Lagrance functions at Yj)
                        [c] = LagrangMat(Yj,Xj,xc,rho,'1',ScaleOrd);
                        [cx] = LagrangMat(Yj,Xj,xc,rho,'x',ScaleOrd);
                        [cy] = LagrangMat(Yj,Xj,xc,rho,'y',ScaleOrd);
                        [cL] = LagrangMat(Yj,Xj,xc,rho,'L',ScaleOrd);
                        switch op
                            case '1'
                                C(inde,ind) = C(inde,ind) + repmat(w,1,Nind).*c';
                            case 'G'
                                temp = repmat(w,1,Nind).*(cx'+cy')+(repmat(wx,1,Nind)+repmat(wy,1,Nind)).*c';
                                C(inde,ind) = C(inde,ind) + temp;
                            case 'L'
                                temp1 = repmat(w,1,Nind).*cL';
                                temp2 = 2*(repmat(wx,1,Nind).*cx'+repmat(wy,1,Nind).*cy');
                                temp3 = repmat(wL,1,Nind).*c';
                                tempL = temp1+temp2+temp3;
                                % inserting weights into global matrices and updating
                                C(inde,ind) = C(inde,ind) + tempL;
                        end
                    end
                end
        end
end
