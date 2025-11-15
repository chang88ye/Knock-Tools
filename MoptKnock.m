function [solution] = MoptKnock(model, options)
% % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % 
% This a general bilevel framework to identify genetic knockouts for overproduction
% The inner level problem is in the form of cv-a|v-u|,reflecting the balance between growth and metabolic adjustment
% USAGE:
%
%    [solution] = optYield(model,options)
%
% INPUTS:
%    model:                  Cobra model structure
%    options:                a parameter structure, members include:
%                              *  selectedRxns - a list of candidate reactions that can be knocked out
%                              *  targetRxn    - target reaction for which flux increase leads to high chemical production
%                              *  biomassRxn   - biomass reaction 
%                              *  innerRxns    - reaction to be optimised in the inner level of the bilevel framework 
%                              *  minKO        - minimum number of knockable reactions (default: 0)
%                              *  maxKO        - maximum number of knockable reactions (default: 5) 
%                              *  timeLimit    - run time in seconds (default: 252000)
%                              *  x0           - initialisation of knockout reactions
%                              *  preSol       - solution set that has been found but required not to appear in new solutions
%                      
% OUTPUTS:
%    solution:               normal solution structure, which additionally includes:
%                               * KOset         - a set of reaction knockouts returned 
%                               * biomass       - maximum growth rate in the knockout strain
%                               * minTargetProd - minimum production rate in the knockout strain
%                               * maxTargetProd - minimum production rate in the knockout strain
%                               * deltaF        - metabolic adjustment needed to shift to the knockout strain
% % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % 
% Authors:
%       - Shouyong Jiang 31/01/19
%       - inquires about the implimentation should be directed to math4neu@gmail.com
%
% % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % 


MAXFLUX = 1000;
MAXDUAL = 1;

if (~exist('options','var') || isempty(options) )
    error('No target reaction specified')
else 
    %Default Values
    if isfield(options,'targetRxn')
        selTargetRxns = logical(ismember(model.rxns,options.targetRxn));
        if ~any(selTargetRxns)
            error([options.targetRxns ' not found. Double check spelling.']);
        end
    else
        error('No target reaction specified');
    end
    
    if ~isfield(options,'x0'), options.x0=[]; end
    if ~isfield(options,'preSol'), options.preSol=[]; end
    if ~isfield(options,'method'), options.method='sum'; end
    if ~isfield(options,'innerRxns'), options.innerRxns=model.rxns(model.c==1); end
    if ~isfield(options,'selectedRxns'), options.selectedRxns=model.rxns;end
    if ~isfield(options,'maxKO'), options.maxKO=5; end
    if ~isfield(options,'minKO'), options.minKO=2; end
    if ~isfield(options,'koType'), options.koType='rxns'; end

    % import options to trigger gurobi options
    if ~isfield(options,'iterationLimit'), options.iterationLimit=1e30; end
    if ~isfield(options,'timeLimit'), options.timeLimit=300 ; end
    if ~isfield(options,'Heuristics'), options.Heuristics = 1.0; end
    if ~isfield(options,'MIPFocus'), options.MIPFocus = 1; end
    if ~isfield(options,'ImproveStartGap'), options.ImproveStartGap = Inf; end
end

% solver options
solverOpt.iterationLimit=options.iterationLimit;
solverOpt.timeLimit=options.timeLimit;
solverOpt.Heuristics=options.Heuristics;
solverOpt.MIPFocus=options.MIPFocus;
solverOpt.ImproveStartGap=options.ImproveStartGap;

if isfield(options,'innerRxns')
    selInnerRxns = logical(ismember(model.rxns,options.innerRxns));
    if ~any(selInnerRxns)
        error([options.innerRxns ' not found. Double check spelling.']);
    end
else
    warning('No target specified for inner optimisation, minisation of sum of fluxes is assumed.')
    selInnerRxns = model.c;
end

if isfield(options,'selectedRxns')
    selSelectedRxns = logical(ismember(model.rxns,options.selectedRxns));
end

switch lower(options.koType)
    case 'rxns'
        %% Generate selection reaction matrix
        model.selRxnMatrix = selMatrix(selSelectedRxns)';
        possibleKOList = model.rxns(selSelectedRxns);
        
    case 'genesets'
        %% Generate reaction gene set mapping matrix
        %remove biomass reaction from grRules and generate unique gene set list
        possibleKOList = unique(model.grRules(selSelectedRxns));
        if isempty(possibleKOList{1}), possibleKOList = possibleKOList(2:end); end
        for i = 1:length(possibleKOList)
            model.selRxnMatrix(:,i) =  double(strcmp(possibleKOList{i},model.grRules));
        end
        
    case 'genes'
        %% Use rxnGeneMat as selRxnMatrix
        model.selRxnMatrix = model.rxnGeneMat;
        possibleKOList = model.genes;
    otherwise
        error('Unrecognized KO type')
end

%% Generate koCost if not present
if ~isfield(options,'koCost')
    if isfield(model,'koCost')
        if length(model.koCost) == 1
            options.koCost = ones(length(possibleKOList,1)) * model.koCost;
        else
            options.koCost = model.koCost;
        end
    else
        options.koCost = ones(length(possibleKOList),1);
    end
elseif length(model.koCost) == 1
    options.koCost = ones(length(possibleKOList,1)) * model.koCost;
else
    options.koCost = model.koCost;
end


%% Setup model
model.ub(isinf(model.ub)) = MAXFLUX;
model.ub(model.ub>MAXFLUX) = MAXFLUX;
model.lb(isinf(model.lb)) = -MAXFLUX;
model.lb(model.lb<-MAXFLUX) = -MAXFLUX;
model.rxnsPresent = ones(length(model.rxns),1);

%% Create Baseline
tol=1e-4;
solWT=optimizeCbModel(model);
maxGrowth=floor(solWT.f/tol)*tol;

% solution0 = fluxBalance(model,selTargetRxns);

%% Create bi-level MILP problem
[nMets, nRxns] = size(model.S);
nInt = size(model.selRxnMatrix,2);

if strcmp(options.method, 'max')
    nw=1;
    Iw=ones(nRxns,1);
else
    Iw=speye(nRxns);
    nw=nRxns;
end
% y indicating 
% vj=0,       if   yj=1
% lbj<vj<ubj  else yj=0

% lower level objective
alpha=4e-2;

% upper level objective
beta=0e-5;

% [u, v, w]
S=[
    model.S, sparse(nMets, nRxns+nw);
    sparse(nMets, nRxns) model.S sparse(nMets, nw);
    ];% 2m

H=[ % -cv<-f0
    sparse(1, nRxns) -model.c' sparse(1, nw);
    % |u-v|<w
    speye(nRxns, nRxns) -speye(nRxns, nRxns) -Iw;
    -speye(nRxns, nRxns) speye(nRxns, nRxns) -Iw;
    ];% 2n+1

C=[
    speye(nRxns, nRxns) sparse(nRxns, nRxns+nw);
    sparse(nRxns, nRxns) speye(nRxns, nRxns+nw);
    ]; % 2*n

% upper level objective
c = [selTargetRxns; zeros(nRxns,1); -beta*ones(nw,1);zeros(7*nRxns+2*nMets+1,1); -1e-9*ones(nInt,1) ];

nPrimal=2*nRxns+nw;
nDual=2*nMets+2*nRxns+1+5*nRxns;
% [u, v, w]|[lamda, h,  l1, l2, u1, u2, pi, y]
% [n, n,nw]|[ 2m  2n+1  n    n  n    n  n   i]
A=[
    [S sparse(2*nMets,7*nRxns+2*nMets+nInt+1);]; %=0
    [H sparse(2*nRxns+1,7*nRxns+2*nMets+nInt+1);]; %<[-f0; 0]
    
    % u+lby>lb; v>lb
    [C  sparse(2*nRxns,7*nRxns+2*nMets+1) [model.selRxnMatrix .* repmat(model.lb, 1, nInt); sparse(nRxns, nInt);];]; %>

    % u+uby<ub; v<ub
    [C  sparse(2*nRxns,7*nRxns+2*nMets+1) [model.selRxnMatrix .* repmat(model.ub, 1, nInt); sparse(nRxns, nInt);];]; %<
    
    % ----------------------------------------------------------------------------------
    
    % dualtiy contraints
    [sparse(2*nRxns+nw, 2*nRxns+nw) S'   H'  -C'  C'  speye(2*nRxns+nw,nRxns)  sparse(2*nRxns+nw, nInt);]; %
    
    % pi<D*y
    [sparse(nRxns, 8*nRxns+2*nMets+nw+1) speye(nRxns,nRxns) -model.selRxnMatrix*MAXDUAL ;]; % <0
    
    % pi>-D*y
    [sparse(nRxns, 8*nRxns+2*nMets+nw+1) speye(nRxns,nRxns) model.selRxnMatrix*MAXDUAL ;]; % >0
    
    % strong duality
    [selInnerRxns' sparse(1, nRxns) -alpha*ones(1, nw) sparse(1, 2*nMets) maxGrowth sparse(1,2*nRxns) model.lb' model.lb' -model.ub' -model.ub' sparse(1, nRxns+nInt)]; %=
    
    % sum (yj)<K
    [sparse(1, 9*nRxns+2*nMets+nw+1) options.koCost';];
    
    % sum (yj)>=2
    [sparse(1, 9*nRxns+2*nMets+nw+1) options.koCost';];
    ];

b = [ 
    zeros(2*nMets, 1);
    -maxGrowth;
    zeros(2*nRxns, 1);
    model.lb;
    model.lb;
    model.ub;
    model.ub;
    %------------------Primal-Dual
    selInnerRxns;
    zeros(nRxns, 1);
    -alpha*ones(nw,1);
    
    zeros(nRxns, 1);
    zeros(nRxns, 1);
    0;
    options.maxKO; 
    options.minKO; 
    ];
csense = char(['=' * ones(2*nMets, 1);
    '<';
    '<' * ones(2*nRxns, 1);
    '>' * ones(2*nRxns, 1);
    '<' * ones(2*nRxns, 1);
    % --------------------
    '=' * ones(2*nRxns, 1);
    '>' * ones(nw, 1);
    '<' * ones(nRxns, 1);
    '>' * ones(nRxns, 1);
    '=';
    '<';
    '>';
    ]);
lb = [ 
    model.lb;
    model.lb;
    zeros(nw,1);
    -Inf * ones(2*nMets, 1);
    zeros(2*nRxns+1, 1);
    zeros(4*nRxns, 1);
    -MAXDUAL*ones(nRxns, 1);
    zeros(nInt, 1) 
    ];
ub = [
    model.ub;
    model.ub;
    1e7*ones(nw,1);
    Inf*ones(2*nMets, 1);
    Inf*ones(2*nRxns+1, 1);
    Inf*ones(4*nRxns, 1);
    MAXDUAL*ones(nRxns, 1);
    ones(nInt, 1) 
    ];
vartype = char(['C' * ones(9*nRxns+2*nMets+nw+1, 1);
    'B' * ones(nInt, 1); ]);
osense = -1; %maximize

[~, nPreSols]=size(options.preSol);
for i=1:nPreSols
    A = [A; sparse(1,nPrimal+nDual) ((options.preSol(:,i)==0)-(options.preSol(:,i)==1))'];
    b(end+1) = 1-sum(options.preSol(:,i)==1);
    csense(end+1) = 'G';
end

% goptions.FeasibilityTol = 1e-9;
% goptions.IntFeasTol = 1e-9;
% goptions.outputflag = 1;
% % Time limit to truncate Branch and Bound algorithm:
% goptions.TimeLimit = 100;
% goptions.DisplayInterval = 5;

[bilevelMILPProblem.c, bilevelMILPProblem.A,...
    bilevelMILPProblem.b, bilevelMILPProblem.lb,...
    bilevelMILPProblem.ub, bilevelMILPProblem.csense,...
    bilevelMILPProblem.vartype, bilevelMILPProblem.osense,...
    bilevelMILPProblem.x0] = ...
    deal(c, A, b, lb, ub, csense, vartype, osense, []);

sol= solveCobraMILP(bilevelMILPProblem,solverOpt);

if isempty(sol.full)
    error('no feasible solution can be found.')
end

deltaF=sum(abs(sol.cont(2*nRxns + 1:2*nRxns+nw)));
y= sol.int> 1e-4;

%Generate Solution Structure
fprintf('\nGenerating Output\n');

solution.x=sol.full;
solution.y=y;
solution.KOset = possibleKOList(logical(y));

model.rxnsPresent = ~(model.selRxnMatrix * y);
[solSynMax solSynMin solBiomass] = fluxBalance(model,selTargetRxns,false);
solution.biomass(1) = solBiomass.obj;
solution.minTargetProd(1) = solSynMin.obj;
solution.maxTargetProd(1) = solSynMax.obj;
solution.deltaF=deltaF;
end


function y = shrinkKnockouts(y, model, selTargetRxns)

for iycol = 1:size(y, 2)
    model.rxnsPresent = ~(model.selRxnMatrix * y(:, iycol));
    solution1 = fluxBalance(model, selTargetRxns, false);
    for i = find(y(:, iycol))'
        yt = y(:, iycol);
        yt(i) = 0;
        
        model.rxnsPresent = ~(model.selRxnMatrix * yt);
        solution2 = fluxBalance(model, selTargetRxns, false);
        
        if solution2.obj >= solution1.obj
            y(:, iycol) = yt;
            
            y(:, iycol) = shrinkKnockouts(y(:, iycol), model, selTargetRxns);
        end
    end
end

y = unique(y', 'rows')';
end

function [solSynMax solSynMin solBiomass]  = fluxBalance(model,selTargetRxns,verbFlag)
if nargin < 3
    verbFlag = true;
end
model.x0 = [];
modelb = model;
model_syn = model;

[nMets nRxns] = size(model.S);

yt = model.rxnsPresent;

modelb.A = [ model.S;
    sparse(1:nnz(~yt), find(~yt), ones(nnz(~yt), 1), nnz(~yt), nRxns) ];
modelb.b = [ zeros(nMets, 1);
    zeros(nnz(~yt), 1) ];
modelb.csense = char('E' * ones(1, nMets + nnz(~yt)));
modelb.vartype = char('C' * ones(1, nRxns));
modelb.osense = -1;
solBiomass = solveCobraMILP(modelb);

if isempty(solBiomass.obj)
    solBiomass.obj=0;
end

model_syn.A = [ model.S;
    sparse(1:nnz(~yt), find(~yt), ones(nnz(~yt), 1), nnz(~yt), nRxns);
    model.c' ];
model_syn.b = [ zeros(nMets, 1);
    zeros(nnz(~yt), 1);
    solBiomass.obj ];
model_syn.c = selTargetRxns;
model_syn.csense = char('E' * ones(1, nMets + nnz(~yt) + 1));
model_syn.vartype = char('C' * ones(1, nRxns));
model_syn.osense = -1;
solSynMax = solveCobraMILP(model_syn);
model_syn.osense = 1;
solSynMin = solveCobraMILP(model_syn);

if verbFlag
    fprintf('Biomass flux:    %f\n', solBiomass.obj);
    fprintf('Synthetic flux:  [%f, %f]\n', solSynMin.obj, solSynMax.obj);
end
end
