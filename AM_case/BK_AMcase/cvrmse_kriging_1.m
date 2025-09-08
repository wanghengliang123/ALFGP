% BK for functional outputs under irregular grid conditions
RMSE_FPCA = [];

basePath ='../AM_case/';
X = readtable('../AMcase_data/latin_hypercube_design.csv');
X = table2array(X);
Yy_random = readtable('../AMcase_data/TestForce_matrix.csv');
Yy_random = table2array(Yy_random);
Mm_random = readtable('../AMcase_data/scaled_strain_matrix.csv');

Mm_random = table2array(Mm_random);
Num = 30; % the number of samples
Xx = X(1:Num,:);
Yy_random = Yy_random(1:Num,:)'; 
Mm_random = Mm_random(1:Num,:)';
Yy1 = Yy_random(:,1:30);
Mm1 = Mm_random(:,1:30);
    tic;
    rmse = blind_kriging1(Xx, Mm_random, Yy_random, Mm1, Yy1);
    t = toc;
    fprintf('the total running time is %7.4f s\n',t);
    %% 
    
boxplot(rmse)
writematrix(rmse,'../rmse_AMcase_Bk.csv');

 