
basePath = '../simulation1_data/';
Mm = readtable('../simulation1_data/simulation1_X.csv');
Mm = table2array(Mm);

allData = cell(100, 1);
Num = 30;
RMSE_RAND = [];

for k = 1:100
    
    fileName = sprintf('simulation1_data_%03d.csv', k);
    
    fullPath = fullfile(basePath, fileName);
    allData{k} = readtable(fullPath);

    data = table2array(allData{k});
    Xx = data(1:Num,1:3);
    Yy = data(1:Num,4:23)';Mm = Mm;
    Yy1 = Yy(:,1:10);Mm1 = Mm(:,1:10);
    Seq = 1:1:Num; % sample sequence
    Yp = [];
    SE_RY = [];
    tic;
    for i = 1:1:10
        Sq = Seq;
        Sq(i) = [];
        Sq_test = i;
        Sq_train = Sq;
        [Yp, RY] = rmse_fixed(Xx,Yy,Mm,Yy1,Mm1,Sq_train,Sq_test);
        Yp = [Yp,Yp];
        SE_RY = [SE_RY;RY];
    end
    t = toc;
    fprintf('the total running time for the 10 iterations is %7.4f s\n',t);
    cv_mse = mean(SE_RY);
    cv_rmse = sqrt(cv_mse);
    RMSE_RAND = [RMSE_RAND;cv_rmse];
    fprintf('成功读取文件: %s\n', fullPath);
    
end
RMSE = sqrt(mean(RMSE_RAND,2));
writematrix(RMSE,'../rmse_simulation1_LFGP.csv');
%% 
 figure(1)
 RMSE_LFGP = readtable('rmse_simulation1_LFGP.csv');RMSE_LFGP = table2array(RMSE_LFGP);
 boxplot(RMSE_LFGP)
 ylim([0.37,1]);