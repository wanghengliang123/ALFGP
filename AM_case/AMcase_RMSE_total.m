RMSE_LFGP = readtable('rmse_AMcase_LFGP.csv');RMSE_LFGP = table2array(RMSE_LFGP);RMSE_LFGP = RMSE_LFGP(1:30,:);
RMSE_BK = readtable('rmse_AMcase_BK.csv');RMSE_BK = table2array(RMSE_BK);RMSE_BK = RMSE_BK(1:30,:);
RMSE_FPCA = readtable('rmse_AMcase_FPCA.csv');RMSE_FPCA = table2array(RMSE_FPCA);RMSE_FPCA = RMSE_FPCA(1:30,:);
RMSE_GPFR = readtable('rmse_AMcase_GPFR.csv');RMSE_GPFR=table2array(RMSE_GPFR);RMSE_GPFR = RMSE_GPFR(1:30,:);
RMSE_ALFGP = readtable('rmse_AMcase_ALFGP.csv');
RMSE_ALFGP = RMSE_ALFGP.rmse;RMSE_ALFGP = RMSE_ALFGP(1:30,:);
RMSE=[RMSE_BK,RMSE_FPCA,RMSE_GPFR,RMSE_LFGP,RMSE_ALFGP];

figure
boxplot(RMSE, 'Labels',{'BK','FPCA','GPFR','LFGP','ALFGP'});
ylim([0,3.5]);
ylabel('RMSE','fontsize',16);