% FPCM for functional outputs under irregular grid conditions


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
Seq = 1:1:30;
for i = 1:1:30
    Sq = Seq;
    Sq(i) = [];
    Sq_test = i;
    Sq_train = Sq;
    Yy = Yy_random(:,Sq_train); 
    Mm = Mm_random(:,Sq_train);
    Yy1 = Yy_random(:,Sq_test);
    Mm1 = Mm_random(:,Sq_test);
    tic;
    [SE_RY] = rmse_FPCA_1(X,X,Yy,Yy1,Mm,Mm1,Sq_test,Sq_train);
    RMSE_FPCA = [RMSE_FPCA;SE_RY];
end
    t = toc;
    fprintf('the total running time is %7.4f s\n',t);

%% 
figure(1)
RMSE_RAND = sqrt(mean(RMSE_FPCA,2));
writematrix(RMSE_RAND,'../rmse_AMcase_FPCA.csv');
boxplot(RMSE_RAND)
% RMSE = sqrt(mean(RMSE_FPCA.^2,2));
% ylim([0.37,0.48]);
% xlswrite('RMSE_FPCA_R_1.xlsx',RMSE_FPCA);