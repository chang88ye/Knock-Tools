function [solution] = MoptYield(model,options)
% % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % 
% This a general bilevel framework to identify genetic knockouts for overproduction
% The inner and out problems are in the form of cv/(a||v||+b)
% USAGE:
%
%    [solution] = MoptYield(model, options)
%
% INPUTS:
%    model:                  Cobra model structure
%    options:                a parameter structure, members include:
%                              *  substrateRxn - carbon source uptake reaction ('EX_glc__D_e' by default)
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
MAXDUAL = 1000;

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
    if ~isfield(options,'substrateRxn'), options.substrateRxn='EX_glc__D_e'; end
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
end

% cofficient for substrateRxn should be negative becuase uptake rate is negative.
selSubstrateRxns = -logical(ismember(model.rxns,options.substrateRxn));
if ~any(selSubstrateRxns)
    error([options.substrateRxn ' not found. Double check spelling.']);
end

if isfield(options,'innerRxns')
    selInnerRxns = logical(ismember(model.rxns,options.innerRxns));
    if ~any(selInnerRxns)
        error([options.innerRxns ' not found. Double check spelling.']);
    end
else
    warning('No target specified for inner optimisation, minisation of sum of fluxes is assumed.')
    selInnerRxns = 0*model.c;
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

% solution0 = fluxBalance(model,selTargetRxns);

%% Create bi-level MILP problem
[nMets, nRxns] = size(model.S);
nInt = size(model.selRxnMatrix,2);


% r=1/(v_glc+beta); % beta=1;
rUB=1;
if strcmp(options.method, 'max')
    nw=1;
    Iw=ones(nRxns,1);
    wUB=rUB*max(model.ub-model.lb);
else % sum of flux difference (by default)
    Iw=speye(nRxns);
    nw=nRxns;
    wUB=rUB*(model.ub-model.lb);
end

solutionWT=optimizeCbModel(model);
maxGrowth=floor(solutionWT.f/1e-4)*1e-4;

% y indicating 
% vj=0,       if   yj=1
% lbj<vj<ubj  else yj=0



% lower level objective
alpha=1e-4;

%   x= [ r, u,  w, z ]
%size =[ 1  n   n  i ]
%restr=[ p  r   p  p ]
A0=[% r                   u                       v                         w                           z
    [sparse(nMets,1)      model.S                 sparse(nMets, nRxns)      sparse(nMets,nw)            sparse(nMets,nInt);]; % S*u=0 lamda_1 free variable
    [sparse(nMets,1)      sparse(nMets, nRxns)    model.S                   sparse(nMets,nw)            sparse(nMets,nInt);]; % S*v=0 lamda_1 free variable
    [-model.ub            speye(nRxns, nRxns)     sparse(nRxns, nRxns)      sparse(nRxns,nw)            model.selRxnMatrix .* repmat(model.ub, 1, nInt);]; %  u-ubr+ubz<0
    [model.lb             -speye(nRxns,nRxns)     sparse(nRxns, nRxns)      sparse(nRxns,nw)            -model.selRxnMatrix .* repmat(model.lb, 1, nInt);]; %  u-lbr+lbz>0
    [-model.ub            sparse(nRxns, nRxns)    speye(nRxns, nRxns)       sparse(nRxns,nw)            sparse(nRxns, nInt);]; %  v-ubr<0
    [model.lb             sparse(nRxns, nRxns)    -speye(nRxns,nRxns)       sparse(nRxns,nw)            sparse(nRxns, nInt);]; %  v-lbr>0
    [sparse(nRxns,1)      speye(nRxns, nRxns)     -speye(nRxns,nRxns)       -Iw                         sparse(nRxns, nInt);]; %  u-v<w
    [sparse(nRxns,1)      -speye(nRxns,nRxns)     speye(nRxns,nRxns)        -Iw                         sparse(nRxns, nInt);]; %  -u+v<-w
    [maxGrowth            sparse(1,nRxns)         -model.c'                 sparse(1,nw)                sparse(1, nInt);];     %  -cv+rf0<0
    [1                    selSubstrateRxns'       sparse(1, nRxns)          sparse(1,nw)                sparse(1, nInt);];     %  u_glc+br=1,b=1;
    ]; % 2m+6*n+2

% auxilary matrix for dual variables that indicate z=yr 
B0=[
    [sparse(nInt,1)      sparse(nInt, nRxns)      sparse(nInt, nRxns)       sparse(nInt, nw)            speye(nInt,nInt) ];
    [-ones(nInt,1)       sparse(nInt, nRxns)      sparse(nInt, nRxns)       sparse(nInt, nw)            sparse(nInt,nInt) ];
    ];

nPrimal=2*nRxns+nw+nInt+1;
nDual=2*nMets+6*nRxns+2*nInt+2;

% upper level objective
c = [0; selTargetRxns; zeros(nRxns+nw+nInt,1); zeros(nDual+nInt,1)];

%   x= [ r, u, v, w, z  | lamda, gama, eta,  pi, qi  y]
%size =[ 1  n  n nw  i  |  2m     6n    2    i,  i   i]
%restr=[ p  r  r  p  p  |  r      p     r    r,  r   b]

A = [ 
    [A0                                                                                                                            sparse(2*nMets+6*nRxns+2, nDual+nInt);]; 
    [-ones(nInt,1)       sparse(nInt,nRxns)       sparse(nInt, nRxns)       sparse(nInt,nw)            speye(nInt, nInt)]          sparse(nInt, nDual+nInt);    %  z<r
    [sparse(nInt,1)      sparse(nInt,nRxns)       sparse(nInt, nRxns)       sparse(nInt,nw)            speye(nInt, nInt)]          sparse(nInt, nDual)    -speye(nInt, nInt)*MAXDUAL; % z<My
    [ones(nInt,1)        sparse(nInt,nRxns)       sparse(nInt, nRxns)       sparse(nInt,nw)            -speye(nInt, nInt)]         sparse(nInt, nDual)    speye(nInt, nInt)*MAXDUAL;  % z>r-M(1-y)
    
    % duality constraints
    [sparse(nPrimal,nPrimal)            A0'                                B0'                                       sparse(nPrimal,nInt)];
    
    % qi=piy
    sparse(nInt, nPrimal)            sparse(nInt, nDual-2*nInt)       sparse(nInt,nInt)      speye(nInt,nInt)        -speye(nInt,nInt)*MAXDUAL; % qi<Dy
    sparse(nInt, nPrimal)            sparse(nInt, nDual-2*nInt)       sparse(nInt,nInt)      -speye(nInt,nInt)       -speye(nInt,nInt)*MAXDUAL;% qi>-Dy
    sparse(nInt, nPrimal)            sparse(nInt, nDual-2*nInt)       -speye(nInt,nInt)      speye(nInt,nInt)        speye(nInt,nInt)*MAXDUAL; % qi<pi+M(1-y)
    sparse(nInt, nPrimal)            sparse(nInt, nDual-2*nInt)       speye(nInt,nInt)       -speye(nInt,nInt)       speye(nInt,nInt)*MAXDUAL;% qi>pi-M(1-y)
    
    % strong duality
    [0     selInnerRxns'    sparse(1, nRxns)    -alpha*ones(1, nw)   sparse(1, nInt)]        sparse(1,2*nMets+6*nRxns+1)   -1   sparse(1,3*nInt);
   
    % sum (yj)<K
    sparse(1, nPrimal)                                                                                  sparse(1, nDual)           options.koCost';  
    % sum (yj)>=2
    sparse(1, nPrimal)                                                                                  sparse(1, nDual)           options.koCost';  
    ];

b = [ zeros(2*nMets, 1);
    zeros(2*nRxns, 1);
    zeros(2*nRxns, 1);
    zeros(2*nRxns, 1);
    0
    1;
    zeros(nInt, 1);
    zeros(nInt,1);
    MAXDUAL*ones(nInt,1)
    % dual
    0;
    selInnerRxns;
    zeros(nRxns,1);
    -alpha*ones(nw,1);
    zeros(nInt,1);
    zeros(2*nInt, 1);
    MAXDUAL*ones(2*nInt,1);
    0;
    options.maxKO;
    options.minKO;
    ];
csense = char(['=' * ones(2*nMets, 1);
    '<' * ones(6*nRxns+1, 1);
    '=';
    '<' * ones(3*nInt, 1);
    % dual
    '>';
    '=' * ones(2*nRxns, 1);
    '>' * ones(nw+nInt, 1);
    '<' * ones(4*nInt, 1);
    '=';
    '<';
    '>';
    ]);

H=Inf;
lb = [
    0;
    rUB*min(0,model.lb); % just prevent infeasibility for positive fluxes, e.g ATPM which is lower than rUB*model.lb
    rUB*min(0,model.lb); % just prevent infeasibility for positive fluxes, e.g ATPM which is lower than rUB*model.lb
    zeros(nw,1);
    zeros(nInt,1);
    -Inf * ones(2*nMets, 1);
    zeros(6*nRxns+1, 1);
    -H;
    -H * ones(2*nInt, 1);
    zeros(nInt, 1) ];
ub = [
    rUB;
    rUB*[model.ub; model.ub];
    wUB;
    rUB*ones(nInt,1);
    Inf * ones(2*nMets, 1);
    H * ones(6*nRxns+1, 1);
    H;
    H * ones(2*nInt, 1);
    ones(nInt, 1) ];
vartype = char(['C' * ones(1, 1);
    'C' * ones(2*nRxns, 1);
    'C' * ones(nw+nInt, 1);
    'C' * ones(2*nMets, 1);
    'C' * ones(6*nRxns+1, 1);
    'C' ;
    'C' * ones(2*nInt, 1);
    'B' * ones(nInt, 1); ]);
osense = -1; %maximize

[~, nPreSols]=size(options.preSol);
for i=1:nPreSols
    A = [A; sparse(1,nPrimal+nDual) ~options.preSol(:,i)'];
    b(end+1) = 1;
    csense(end+1) = 'G';
end


[bilevelMILPProblem.c, bilevelMILPProblem.A,...
    bilevelMILPProblem.b, bilevelMILPProblem.lb,...
    bilevelMILPProblem.ub, bilevelMILPProblem.csense,...
    bilevelMILPProblem.vartype, bilevelMILPProblem.osense,...
    bilevelMILPProblem.x0] = ...
    deal(c, A, b, lb, ub, csense, vartype, osense, options.x0);

sol= solveCobraMILP(bilevelMILPProblem,solverOpt);
% [x, fval] = gurobi_GDBB(c, osense, A, b, csense, lb, ub, vartype, options);
if isempty(sol.full)
    warning('no feasible solution can be found.')
    solution.x=[];
    solution.ysolution.y=[];
    solution.KOset={};
    solution.biomass(1) = 0;
    solution.minTargetProd(1) = 0;
    solution.maxTargetProd(1) = 0;
else
    solution.x=sol.full;
    y= sol.int> 1e-4;
    %Generate Solution Structure
    fprintf('\nGenerating Output\n');
    
    solution.y=y;
    solution.KOset = possibleKOList(logical(y));
    
    model.rxnsPresent = ~(model.selRxnMatrix * y);
    [solSynMax solSynMin solBiomass] = fluxBalance(model,selTargetRxns,false);
    solution.biomass(1) = solBiomass.obj;
    solution.minTargetProd(1) = solSynMin.obj;
    solution.maxTargetProd(1) = solSynMax.obj;
end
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
