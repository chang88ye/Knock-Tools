function [solution] = optKnock(model, options)
% % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % 
% This a general bilevel framework to identify genetic knockouts for overproduction
% The inner problem is in the form of cv-a||v|| (where a is zero by default in optKnock)
% USAGE:
%
%    [solution] = optKnock(model, options)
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

%% Create bi-level MILP problem
[nMets, nRxns] = size(model.S);
nInt = size(model.selRxnMatrix,2);

if strcmp(options.method, 'max')
    nw=1;
    Iw=ones(nRxns,1);
else % sum of flux difference (by default)
    Iw=speye(nRxns);
    nw=nRxns;
end

jMu = find(~isinf(model.lb));
nMu = length(jMu);
jNu = find(~isinf(model.ub));
nNu = length(jNu);

% y indicating 
% vj=0,       if   yj=1
% lbj<vj<ubj  else yj=0

% lower level objective
alpha=0e-3;

% upper level objective
c = [selTargetRxns; zeros(nw,1); zeros(5*nRxns+nMets+nInt,1)];

%x= [ v                     e                             lambda            ksi                     alpha                                           beta                                              pi                              y                                           ]
A = [ 
    % Sv=0   //mass balance
    model.S                 sparse(nMets,nw)          sparse(nMets, nMets+2*nRxns)              sparse(nMets, nMu)                              sparse(nMets, nNu)                              sparse(nMets, nRxns)            sparse(nMets, nInt);
    % v<e
    speye(nRxns)            -Iw                       sparse(nRxns, nMets+2*nRxns)              sparse(nRxns, nMu)                              sparse(nRxns, nNu)                              sparse(nRxns, nRxns)            sparse(nRxns, nInt);
    % -v<e
    -speye(nRxns)           -Iw                       sparse(nRxns, nMets+2*nRxns)              sparse(nRxns, nMu)                              sparse(nRxns, nNu)                              sparse(nRxns, nRxns)            sparse(nRxns, nInt);
    
    
    % c=lamda_iS_i +ksi_1-ksi_2+beta-alpha -ksi+ pi //dual constraints
    sparse(nRxns, nRxns)    sparse(nRxns, nw)          model.S'   [speye(nRxns)  -speye(nRxns)]  -sparse(jMu, 1:nMu, ones(nMu, 1), nRxns, nMu)   sparse(jNu, 1:nNu, ones(nNu, 1), nRxns, nNu)    speye(nRxns)                    sparse(nRxns, nInt);
    
    sparse(nw, nRxns)       sparse(nw, nw)             [sparse(nw, nMets) -Iw'  -Iw']   sparse(nw, nMu+nNu+nRxns+nInt);

    % lbj(1-yj)<vj
    speye(nRxns)            sparse(nRxns, nw)          sparse(nRxns, nMets+2*nRxns)              sparse(nRxns, nMu)                              sparse(nRxns, nNu)                              sparse(nRxns, nRxns)            model.selRxnMatrix .* repmat(model.lb, 1, nInt);
    % ubj(1-yj)>vj
    speye(nRxns)            sparse(nRxns, nw)          sparse(nRxns, nMets+2*nRxns)              sparse(nRxns, nMu)                              sparse(nRxns, nNu)                              sparse(nRxns, nRxns)            model.selRxnMatrix .* repmat(model.ub, 1, nInt);
    % -Hyj<pi_j
    sparse(nRxns, nRxns)    sparse(nRxns, nw)          sparse(nRxns, nMets+2*nRxns)              sparse(nRxns, nMu)                              sparse(nRxns, nNu)                              speye(nRxns)                    model.selRxnMatrix * MAXDUAL;
    % Hyj>pi_j
    sparse(nRxns, nRxns)    sparse(nRxns, nw)          sparse(nRxns, nMets+2*nRxns)              sparse(nRxns, nMu)                              sparse(nRxns, nNu)                              speye(nRxns)                    -model.selRxnMatrix * MAXDUAL;
    % c^Tv=ub^T mu-lb^T ksi     strong duality
    selInnerRxns'           -alpha*ones(1,nw)          sparse(1, nMets+2*nRxns)                  model.lb(jMu)'                                  -model.ub(jNu)'                                 sparse(1, nRxns)                sparse(1, nInt);
    % sum (yj)<K
    sparse(1, nRxns)        sparse(1,nw)               sparse(1, nMets+2*nRxns)                  sparse(1, nMu)                                  sparse(1, nNu)                                  sparse(1, nRxns)                options.koCost'; 
    % sum (yj)>=2
    sparse(1, nRxns)        sparse(1,nw)               sparse(1, nMets+2*nRxns)                  sparse(1, nMu)                                  sparse(1, nNu)                                  sparse(1, nRxns)                options.koCost'; 
    ];
b = [ zeros(nMets, 1);
    zeros(nRxns, 1);
    zeros(nRxns, 1);
    selInnerRxns;
    -alpha*ones(nw, 1);
    model.lb;
    model.ub;
    zeros(nRxns, 1);
    zeros(nRxns, 1);
    0;
    options.maxKO;
    options.minKO;
    ];
csense = char(['=' * ones(nMets, 1);
    '<' * ones(nRxns, 1);
    '<' * ones(nRxns, 1);
    '=' * ones(nRxns, 1);
    '>' * ones(nw, 1);
    '>' * ones(nRxns, 1);
    '<' * ones(nRxns, 1);
    '>' * ones(nRxns, 1);
    '<' * ones(nRxns, 1);
    '=';
    '<';
    '>';
    ]);
lb = [ model.lb;
    zeros(nw,1);
    -Inf * ones(nMets, 1);
    zeros(2*nRxns,1);
    zeros(nMu, 1);
    zeros(nNu, 1);
    - ones(nRxns, 1);
    zeros(nInt, 1) ];
ub = [ model.ub;
    Inf * ones(nw, 1);
    Inf * ones(nMets, 1);
    Inf * ones(2*nRxns, 1);
    Inf * ones(nMu, 1);
    Inf * ones(nNu, 1);
     ones(nRxns, 1);
    ones(nInt, 1) ];
vartype = char(['C' * ones(nRxns, 1);
    'C' * ones(nw, 1);
    'C' * ones(nMets, 1);
    'C' * ones(nRxns, 1);
    'C' * ones(nRxns, 1);
    'C' * ones(nMu, 1);
    'C' * ones(nNu, 1);
    'C' * ones(nRxns, 1);
    'B' * ones(nInt, 1); ]);
osense = -1; %maximize

[~, nPreSols]=size(options.preSol);
for i=1:nPreSols
    A = [A; sparse(1,6*nRxns+nMets+nw) ((options.preSol(:,i)==0)-(options.preSol(:,i)==1))'];
    b(end+1) = 1-sum(options.preSol(:,i)==1);
    csense(end+1) = 'G';
end

[bilevelMILPProblem.c, bilevelMILPProblem.A,...
    bilevelMILPProblem.b, bilevelMILPProblem.lb,...
    bilevelMILPProblem.ub, bilevelMILPProblem.csense,...
    bilevelMILPProblem.vartype, bilevelMILPProblem.osense,...
    bilevelMILPProblem.x0] = ...
    deal(c, A, b, lb, ub, csense, vartype, osense, options.x0);
solverOpt.OutputFlag=1;
sol= solveCobraMILP(bilevelMILPProblem,solverOpt);
% [x, fval] = gurobi_GDBB(c, osense, A, b, csense, lb, ub, vartype, options);
if isempty(sol.full)
    error('no feasible solution can be found.')
end

solution.x=sol.full;
y= sol.int> 1e-4;
deltaF=sum(sol.cont(nRxns+1:nRxns+nw));

%Generate Solution Structure
fprintf('\nGenerating Output\n');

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
