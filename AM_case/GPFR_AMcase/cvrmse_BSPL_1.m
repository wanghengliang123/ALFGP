% BLM for functional outputs under irregular grid conditions
RMSE_BSPL = [];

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
    SE_RY = rmse_BSPL_1(Xx,Yy_random,Mm_random,Yy1,Mm1);
    t = toc;
    % calculate cross-validated RMSE
    cv_mse = mean(SE_RY,2);
    cv_rmse = sqrt(cv_mse);
    RMSE_BSPL = [RMSE_BSPL;cv_rmse];
    fprintf('the total running time is %7.4f s\n',t);
%% 
 boxplot(RMSE_BSPL);
 writematrix(RMSE_BSPL,'../rmse_AMcase_GPFR.csv');
% ylim([0.37,0.48]);
% xlswrite('RMSE_BSPL_R_1.xlsx',RMSE_BSPL);