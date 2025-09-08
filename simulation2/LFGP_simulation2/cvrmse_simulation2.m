
basePath = '../simulation2_data/';
Mm = readtable('../simulation2_data/simulation2_X.csv');
Mm = table2array(Mm);

allData = cell(100, 1);
Num = 30;
RMSE_RAND = [];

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
    for i = 1:1:10
        Sq = Seq;
        Sq(i) = [];
        Sq_test = i;
        Sq_train = Sq;
        RY = rmse_fixed(Xx,Yy,Mm,Yy1,Mm1,Sq_train,Sq_test);
        SE_RY = [SE_RY;RY];
    end
    t = toc;
    fprintf('the total running time for the 20 iterations is %7.4f s\n',t);
    cv_mse = mean(SE_RY);
    cv_rmse = sqrt(cv_mse);
    RMSE_RAND = [RMSE_RAND;cv_rmse];
    fprintf('成功读取文件: %s\n', fullPath);
    
end

%writematrix(RMSE,'../rmse_simulation2_LFGP.csv');
%% 
 figure(1)
 RMSE_LFGP = readtable('rmse_simulation2_LFGP.csv');RMSE_LFGP = table2array(RMSE_LFGP);
 boxplot(RMSE_LFGP)
 ylim([0.37,1]);