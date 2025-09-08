basePath = '../AM_case/';
X = readtable('../AMcase_data/latin_hypercube_design.csv');
X = table2array(X);
Yy_random = readtable('../AMcase_data/TestForce_matrix.csv');
Yy_random = table2array(Yy_random);
Mm_random = readtable('../AMcase_data/scaled_strain_matrix.csv');
Mm_random = table2array(Mm_random);

% predicting functional responses and calculating RMSE
Num = 30; % the number of samples
Xx = X(1:Num,:);
Yy_random = Yy_random(1:Num,:)'; 
Mm_random = Mm_random(1:Num,:)';
Yy1 = Yy_random(:,1:30);
Mm1 = Mm_random(:,1:30);
Seq = 1:1:Num;
SE_RY = []; YP = [];

tic;
for i = 1:1:30
        Sq = Seq;
        Sq(i) = [];
        Sq_test = i;
        Sq_train = Sq;
        [Yp,RY] = rmse_random(Xx,Yy_random,Mm_random,Yy1,Mm1,Sq_train,Sq_test);
        YP = [YP;Yp];
        SE_RY = [SE_RY;RY];
end
t = toc;
fprintf('the total running time for the 5 iterations is %7.4f s\n',t);

%% 
figure(1)
RMSE_RAND = sqrt(mean(SE_RY,2));
writematrix(RMSE_RAND,'../rmse_AMcase_LFGP.csv');
boxplot(RMSE_RAND)
% plotting the predictive curve for testing sample
%figure(2)
%plot(Mm1(:,24)',YP(24,:),'r');
%hold on
%plot(Mm1(:,24),Yy1(:,24),'*b');
