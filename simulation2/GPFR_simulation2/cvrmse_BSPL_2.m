% GPFR for functional outputs under regular grid conditions
basePath = '../simulation2_data/';
Mm = readtable('../simulation2_data/simulation2_X.csv');
Mm = table2array(Mm);

allData = cell(100, 1);
Num = 30;
RMSE_BSPL = [];

for k = 1:100
    
    fileName = sprintf('simulation2_data_%03d.csv', k);
    
    fullPath = fullfile(basePath, fileName);
    allData{k} = readtable(fullPath);

    data = table2array(allData{k});
    Xx = data(1:Num,1:12);
    Yy = data(1:Num,13:22)';Mm = Mm;
    Yy1 = Yy(:,1:10);Mm1 = Mm(:,1:10);
    Seq = 1:1:Num; % sample sequence
    SE_RY = [];
    tic;
    SE_RY = rmse_BSPL_2(Xx,Yy,Mm,Yy1,Mm1);
    t = toc;
    fprintf('the total running time for the 20 iterations is %7.4f s\n',t);
    cv_mse = mean(SE_RY);
    cv_rmse = sqrt(cv_mse);
    RMSE_BSPL = [RMSE_BSPL;cv_rmse]
    fprintf('成功读取文件: %s\n', fullPath);
    
end
%writematrix(RMSE_BSPL,'../rmse_simulation2_GPFR.csv');
%% 
 RMSE_GPFR = readtable('rmse_simulation2_GPFR.csv');RMSE_GPFR = table2array(RMSE_GPFR);
 boxplot(RMSE_GPFR);
 ylim([0.37,1]);
 