% BK for functional outputs under regular grid conditions
basePath = '../simulation1_data/';
Mm = readtable('../simulation1_data/simulation1_X.csv');
Mm = table2array(Mm);

allData = cell(100, 1);
Num = 30;
RMSE_BK = [];

for k = 1:100
    
    fileName = sprintf('simulation1_data_%03d.csv', k);
    
    fullPath = fullfile(basePath, fileName);
    allData{k} = readtable(fullPath);

    data = table2array(allData{k});
    Xx = data(1:Num,1:3);
    Yy = data(1:Num,4:23)';Mm = Mm;
    Yy1 = Yy(:,1:10);Mm1 = Mm(:,1:10);
    Seq = 1:1:Num; % sample sequence
    SE_RY = [];
    tic;
    rmse = blind_kriging2(Xx, Mm, Yy, Mm1, Yy1);
    t = toc;
    fprintf('the total running time for the 20 iterations is %7.4f s\n',t);
    RMSE_BK = [RMSE_BK;rmse];
    fprintf('成功读取文件: %s\n', fullPath);
    
end
RMSE = sqrt(mean(RMSE_BK,2));
writematrix(RMSE,'../rmse_simulation1_BK.csv');
%% 

% xlswrite('RMSE_KRIG_R_1_regular.xlsx',RMSE);
RMSE_BK = readtable('/rmse_simulation1_BK.csv');RMSE_BK = table2array(RMSE_BK);
boxplot(RMSE);
