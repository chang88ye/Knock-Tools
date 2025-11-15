clear;
close all;

load('e_coli_core.mat');
model=e_coli_core;


model.csense=model.csense';
biomassRxn=model.rxns{model.c==1};

targetRxn='EX_succ_e';
targetID=findRxnIDs(model,targetRxn);


oxygenRxn='EX_o2_e';
substrate='EX_glc__D_e';
model = changeRxnBounds(model,'EX_glc__D_e',0,'l');
model = changeRxnBounds(model,{substrate,oxygenRxn},[-20,-20],{'l','l'});

orimodel=model;

 
model.lb(model.lb<-100)=-100;
model.ub(model.ub>100)=100;
optimizeCbModel(model)

%% choose candidate rxns to knock out
selectedRxns=getSelectedRxns(model,targetRxn);

    disp(['The size of candidates for knockout is: ', num2str(length(selectedRxns))]);

    geneDelFlag = false;
    nPts = 30;
    figure(1)
    colors = jet(25);
    hold on
    solWT=optimizeCbModel(model);
    maxGrowth=solWT.f;
    productionEnvelope(model,{},'r',targetRxn,biomassRxn,geneDelFlag,nPts);
    xlabel('Biomass', 'FontSize', 20);
    ylabel('Production Rate', 'FontSize', 20);
    
    x0=[];
    preSol=[];
    values=[];
    koSol={};
    selectedRxns=setdiff(selectedRxns, {'ATPM', biomassRxn, targetRxn});
    
    options.substrateRxn=substrate;
    options.selectedRxns=selectedRxns;
    options.targetRxn=targetRxn;
    options.biomassRxn=biomassRxn;
    options.innerRxns=biomassRxn;
    options.maxKO=5;
    options.minKO=2;
    options.timeLimit=100;
    
    method=1;
    growthRange=linspace(0.1*maxGrowth,0.1*maxGrowth, 1);
    
    % enable parall computing environment
    environment = getEnvironment();
    for method=2:2
        restoreEnvironment(environment,0);
        x0=[];
        preSol=[];
        values=[];
        koSol={};
        h=figure(method);
        for p=1:length(growthRange)
            tmodel = changeRxnBounds(model,biomassRxn,growthRange(p),'l');
%             tmodel = changeRxnBounds(tmodel,targetRxn, 5,'l');
            solution = runKnock(tmodel,method, x0, preSol, options)
            
            %     deletions=solution.KOset;
            %tmpDelSet=cellfun(@(x) strsplit(x,'/'), solution.KOset, 'UniformOutput',false);
            %deletions=cellfun(@(v)v(1),tmpDelSet);
            
            values(end+1,:)=[solution.biomass, solution.minTargetProd, solution.maxTargetProd, solution.deltaF];
            koSol(end+1,:)=[solution.KOset',cell(1,options.maxKO-length(solution.KOset))];
            %     r=randi([1,100],1);
            %     [biomassValues,targetValues] = yieldEnvelope(model,deletions,colors(p,:),targetRxn,biomassRxn,geneDelFlag,nPts);
            productionEnvelope(model,solution.KOset,colors(p,:),targetRxn,biomassRxn,geneDelFlag,nPts);
            x0=solution.x;
            preSol(:,end+1)=solution.y;
            hold on;
        end
        productionEnvelope(model,{},'r',targetRxn,biomassRxn,geneDelFlag,nPts);
            
        tabnums=array2table(values,'VariableNames',{'biomass','minProd','maxProd','metabolic_adjustment'});
        tabstrs=cell2table(koSol, 'VariableNames',cellfun(@(x) ['ko' num2str(x)],num2cell(1:options.maxKO),'UniformOutput',false));
        tabs=[tabnums,tabstrs];
        
        tmpSet=strsplit(targetRxn,'/');
        filename=[tmpSet{1}, '_KO', num2str(options.maxKO), '_', options.innerRxns, '_', model.description, '_method_',solution.method];
        saveResults(tabs, filename)
        saveas(h,['results', filesep, filename], 'fig')
    end

    
    
%% subfunctions
function saveResults(tabVal, filename)
if ~exist('results', 'dir')
    mkdir('results');
end

writetable(tabVal,['results', filesep, filename,'.csv']);
save(['results', filesep, filename, '.mat'], 'tabVal');
end

function solution = runKnock(model,method, x0, preSol, options)
options.x=x0;
options.preSol=preSol;
switch(method)
    case 1, %  essentially the same as optKnock, apart from sum of fluxes as a optional penalty for the inner problem
        solution = optKnock(model, options);
        solution.method='optKnock';
    case 2, % inner level problem is max. growth, and min metabolic adjustment simultaneously
        solution = MoptKnock(model, options);
        solution.method='MoptKnock';
    case 3, % outer level problem is max. produc yield whereas inner level max. growth yield
        solution = optYield(model, options);
        solution.method='optYield';
    case 4, % similar to optYield, except that the inner level is max. growth, and min metabolic adjustment simultaneously
        solution = MoptYield(model, options);
        solution.method='MoptYield';
end
modelDel=changeRxnBounds(model,solution.KOset,zeros(size(solution.KOset)),'b');
[~,~, solution.deltaF] = linearMOMA(model, modelDel);
end


function selectedRxns=getSelectedRxns(model,targetRxn)
% Select reactions to be explored by the optKnock algorithm
[~,nonTransRxns] = findTransRxns(model,true);
[~,ATPMnumber] = ismember('ATPM',nonTransRxns); % Identify ATPM reaction number
[~,BioMassnumber] = ismember(model.rxns(model.c==1),nonTransRxns); % Identify biomass reaction number
[~,Targetnumber] = ismember(targetRxn,nonTransRxns); % Identify target reaction number
ATP_Bio_Targ=nonzeros([Targetnumber, ATPMnumber, BioMassnumber]);
nonTransRxns(ATP_Bio_Targ)=[];
selectedRxns =nonTransRxns;
end
