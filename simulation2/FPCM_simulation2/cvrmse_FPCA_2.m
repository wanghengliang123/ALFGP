% FPCM for functional outputs under regular grid conditions
basePath = '../simulation2_data/';
Mm = readtable('../simulation2_data/simulation2_X.csv');
Mm = table2array(Mm);

allData = cell(100, 1);
Num = 30;
RMSE_FPCA = [];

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
    SE_RY = rmse_FPCA_2(Xx,Xx,Yy,Yy1,Mm,Mm1);
    t = toc;
    fprintf('the total running time for the 20 iterations is %7.4f s\n',t);
    cv_mse = mean(SE_RY);
    cv_rmse = sqrt(cv_mse);
    RMSE_FPCA = [RMSE_FPCA;cv_rmse];
    fprintf('成功读取文件: %s\n', fullPath);
    
end
RMSE = sqrt(mean(RMSE_FPCA,2));
writematrix(RMSE,'../rmse_simulation2_FPCA.csv');
%% 
 RMSE_FPCA = readtable('rmse_simulation2_FPCA.csv');RMSE_FPCA = table2array(RMSE_FPCA);
 boxplot(RMSE_FPCA)
 ylim([0.37,1.2]);
 