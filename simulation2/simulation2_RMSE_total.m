RMSE_LFGP = readtable('rmse_simulation2_LFGP.csv');RMSE_LFGP = table2array(RMSE_LFGP);
RMSE_BK = readtable('rmse_simulation2_BK.csv');RMSE_BK = table2array(RMSE_BK);
RMSE_FPCA = readtable('rmse_simulation2_FPCA.csv');RMSE_FPCA = table2array(RMSE_FPCA);
RMSE_GPFR = readtable('rmse_simulation2_GPFR.csv');RMSE_GPFR=table2array(RMSE_GPFR);
RMSE_ALFGP = readtable('rmse_simulation2_ALFGP.csv');RMSE_ALFGP = RMSE_ALFGP.rmse;
RMSE_ALFGP = reshape(RMSE_ALFGP, 10, []);  
RMSE_ALFGP = mean(RMSE_ALFGP, 1)';

RMSE = [RMSE_BK,RMSE_FPCA,RMSE_GPFR,RMSE_LFGP,RMSE_ALFGP];
figure
boxplot(RMSE, 'Labels',{'BK','FPCA','GPFR','LFGP','ALFGP'});
ylim([0,1]);
ylabel('RMSE','fontsize',16);