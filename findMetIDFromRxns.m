function metIDs=findMetIDFromRxns(model, rxnList)

currencyMets = {'h2o','co2','o2','h2o2','nh4','no2','no3','no','h2s',...
    'so3','so4','h','h2','pi','ppi','coa','accoa','ppcoa','aacoa',...
    'butcoa','succoa','atp','gtp','adp','gdp','amp','gmp','nad',...
    'nadp','nadh','nadph','fad','fadh','na1','ahcys','amet','thf','mlthf',...
    'q8h2','q8','mql8','mqn8','2dmmql8','2dmmq8'};
curMetIDs=findMetIDs(model,currencyMets);

rxnIDs=findRxnIDs(model,rxnList);
rxnIDs=nonzeros(rxnIDs);

metIDs=find(any(model.S(:,rxnIDs),2));
metIDs=setdiff(metIDs, curMetIDs);
end