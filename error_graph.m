prox_grad_data = load('C:\Users\admin\Documents\実験結果\prox_grad_image\prox_grad_data.mat');
dis_prox_grad1_data = load('C:\Users\admin\Documents\実験結果\result_data_5\dis_prox_grad_data.mat');
dis_prox_grad2_data = load('C:\Users\admin\Documents\実験結果\result_data_10\dis_prox_grad_data.mat');
%dis_prox_grad3_data = load('C:\Users\admin\Documents\実験結果\result_data_7\dis_prox_grad_data.mat');

error = prox_grad_data.error;
error1 = dis_prox_grad1_data.error;
error2 = dis_prox_grad2_data.error;
%error3 = dis_prox_grad3_data.error;

iter = prox_grad_data.iter;
iter1 = dis_prox_grad1_data.iter;
iter2 = dis_prox_grad2_data.iter;
%iter3 = dis_prox_grad3_data.iter;

%error = data.error;
%iter = data.iter;

time_sum = sum(prox_grad_data.time);
time1_sum = sum(dis_prox_grad1_data.time);
time2_sum = sum(dis_prox_grad2_data.time);
%time3_sum = sum(dis_prox_grad3_data.time);

tEnd = prox_grad_data.tEnd;
tEnd1 = dis_prox_grad1_data.tEnd;
tEnd2 = dis_prox_grad2_data.tEnd;
%tEnd3 = dis_prox_grad3_data.tEnd;


node_time1 = dis_prox_grad1_data.node_time;
node_time2 = dis_prox_grad2_data.node_time;
%node_time3 = dis_prox_grad3_data.node_time;

clique_time1 = dis_prox_grad1_data.clique_time;
clique_time2 = dis_prox_grad2_data.clique_time;
%clique_time3 = dis_prox_grad3_data.clique_time;

nuclear = prox_grad_data.nuclear_value;
nuclear1 = dis_prox_grad1_data.nuclear_value;
nuclear2 = dis_prox_grad2_data.nuclear_value;
%nuclear3 = dis_prox_grad3_data.nuclear_value;

l1_norm = prox_grad_data.l1_value;
l1_norm1 = dis_prox_grad1_data.l1_value;
l1_norm2 = dis_prox_grad2_data.l1_value;
%l1_norm3 = dis_prox_grad3_data.l1_value;

%set(gca, 'FontSize', 14);

figure(1);
set(gca, 'FontSize', 14);
plot(error(1:iter),'-','Color','g','LineWidth',1.5);
hold on;
plot(error1(1:iter1),'-','Color','b','LineWidth',1.5);
hold on;
plot(error2(1:iter2),'-','Color','r','LineWidth',1.5);
%hold on;
%plot(error3(1:iter3),'-','Color','m','LineWidth',1.5);

%legend('prox\_grad','dis\_prox\_grad','eq-con\_dis\_prox\_grad','FontSize',14,'Location','best');
%legend('近接勾配法によるRPCA(既存法)','分散RPCA:極大クリーク5(提案法)','分散RPCA:極大クリーク10(提案法)','分散RPCA:極大クリーク7(提案法)','FontSize',24);
legend('近接勾配法によるRPCA(既存法)','分散RPCA:極大クリーク5(提案法)','分散RPCA:極大クリーク10(提案法)','FontSize',24,'Location','best');
xlabel('反復回数k', 'FontSize', 14);
ylabel('Error (Frobenius norm)', 'FontSize', 14);
set(gca, 'FontSize', 20);

figure(2);
semilogy(error(1:iter),'-','Color','g','LineWidth',1.5);
hold on;
semilogy(error1(1:iter1),'-','Color','b','LineWidth',1.5);
hold on;
semilogy(error2(1:iter2),'-','Color','r','LineWidth',1.5);
%hold on;
%semilogy(error3(1:iter3),'-','Color','m','LineWidth',1.5);
%legend('prox\_grad','dis\_prox\_grad','eq-con\_dis\_prox\_grad','FontSize',14,'Location','best');
%legend('近接勾配法によるRPCA(既存法)','分散RPCA:極大クリーク5(提案法)','分散RPCA:極大クリーク10(提案法)','分散RPCA:極大クリーク7(提案法)','FontSize',24);
legend('近接勾配法によるRPCA(既存法)','分散RPCA:極大クリーク5(提案法)','分散RPCA:極大クリーク10(提案法)','FontSize',24,'Location','best');
xlabel('反復回数k');
ylabel('Error (Frobenius norm)');
%set(gca, 'FontSize', 20);
set(gca, 'FontSize', 20);


fprintf('sum time prox:%f, dis_prox1:%f, dis_prox2:%f\n',time_sum, time1_sum, time2_sum);
fprintf('ave time prox:%f, dis_prox1:%f, dis_prox2:%f\n',time_sum/iter, time1_sum/iter1, time2_sum/iter2);
fprintf('iteration prox:%d, dis_prox1:%d, dis_prox2:%d\n',iter, iter1, iter2);

fprintf('tEnd prox:%f, dis_prox1:%f, dis_prox2:%f\n',tEnd, tEnd1, tEnd2);

sum_node_time1 = 0;
sum_node_time2 = 0;
%sum_node_time3 = 0;
for i = 1:length(node_time1)
    %fprintf('node %d\n dis_prox1:%f\n dis_prox2:%f \n',i,  sum(node_time1{i}),sum(node_time2{i}));
    %fprintf('average node %d\n dis_prox1:%f\n dis_prox2:%f \n',i,  sum(node_time1{i})/iter1,sum(node_time2{i})/iter2);
    sum_node_time1 = sum_node_time1 + sum(node_time1{i});
    sum_node_time2 = sum_node_time2 + sum(node_time2{i});
    %sum_node_time3 = sum_node_time3 + sum(node_time3{i});

end
fprintf('node ave time dis_prox1:%f\n',  sum_node_time1/(iter1 * length(node_time1)));
fprintf('node ave time dis_prox2:%f\n',  sum_node_time2/(iter2 * length(node_time2)));
%fprintf('node ave time dis_prox3:%f\n',  sum_node_time3/(iter3 * length(node_time3)));


sum_clique_time1 = 0;
sum_clique_time2 = 0;
%sum_clique_time3 = 0;
for i = 1:length(clique_time1)
    %fprintf('clique %d\n dis_prox1:%f\n',i,  sum(clique_time1{i}));
    %fprintf('average clique %d\n dis_prox1:%f\n',i,  sum(clique_time1{i})/iter1);
    sum_clique_time1 = sum_clique_time1 + sum(clique_time1{i});
end

for i = 1:length(clique_time2)
    %fprintf('clique %d\n dis_prox2:%f\n',i,  sum(clique_time2{i}));
    %fprintf('average clique %d\n dis_prox2:%f\n',i,  sum(clique_time2{i})/iter2);
    sum_clique_time2 = sum_clique_time2 + sum(clique_time2{i});
end
%{
for i = 1:length(clique_time3)
    %fprintf('clique %d\n dis_prox2:%f\n',i,  sum(clique_time2{i}));
    %fprintf('average clique %d\n dis_prox2:%f\n',i,  sum(clique_time2{i})/iter2);
    sum_clique_time3 = sum_clique_time3 + sum(clique_time3{i});
end
%}
fprintf('clique ave time dis_prox1:%f\n',  sum_clique_time1/(iter1 * length(clique_time1)));
fprintf('clique ave time dis_prox2:%f\n',  sum_clique_time2/(iter2 * length(clique_time2)));
%fprintf('clique ave time dis_prox3:%f\n',  sum_clique_time3/(iter3 * length(clique_time3)));


figure(3);
set(gca, 'FontSize', 20);
plot(nuclear(1:iter),'-','Color','g','LineWidth',1.5);
hold on;
plot(nuclear1(1:iter1),'-','Color','b','LineWidth',1.5);
hold on;
plot(nuclear2(1:iter2),'-','Color','r','LineWidth',1.5);
%hold on;
%plot(nuclear3(1:iter3),'-','Color','m','LineWidth',1.5);

%legend('prox\_grad','dis\_prox\_grad','eq-con\_dis\_prox\_grad','FontSize',14,'Location','best');
legend('近接勾配法によるRPCA(既存法)','分散RPCA:極大クリーク5(提案法)','分散RPCA:極大クリーク10(提案法)','FontSize',24,'Location','best');
%legend('近接勾配法によるRPCA(既存法)','分散RPCA:極大クリーク5(提案法)','分散RPCA:極大クリーク10(提案法)','分散RPCA:極大クリーク7(提案法)','FontSize',24,'Location','best');
xlabel('反復回数k', 'FontSize', 14);
ylabel('Nuclear norm', 'FontSize', 14);
ylim([0,2.5*10^6]);
set(gca, 'FontSize', 20);

figure(4);
set(gca, 'FontSize', 20);
semilogy(nuclear(1:iter),'-','Color','g','LineWidth',1.5);
hold on;
semilogy(nuclear1(1:iter1),'-','Color','b','LineWidth',1.5);
hold on;
semilogy(nuclear2(1:iter2),'-','Color','r','LineWidth',1.5);
%hold on;
%semilogy(nuclear3(1:iter3),'-','Color','m','LineWidth',1.5);
legend('近接勾配法によるRPCA(既存法)','分散RPCA:極大クリーク5(提案法)','分散RPCA:極大クリーク10(提案法)','FontSize',24,'Location','best');
%legend('近接勾配法によるRPCA(既存法)','分散RPCA:極大クリーク5(提案法)','分散RPCA:極大クリーク10(提案法)','分散RPCA:極大クリーク7(提案法)','FontSize',24,'Location','best');
xlabel('反復回数k', 'FontSize', 14);
ylabel('Nuclear norm', 'FontSize', 14);
set(gca, 'FontSize', 20);

figure(5);
set(gca, 'FontSize', 20);
plot(l1_norm(1:iter),'-','Color','g','LineWidth',1.5);
hold on;
plot(l1_norm1(1:iter1),'-','Color','b','LineWidth',1.5);
hold on;
plot(l1_norm2(1:iter2),'-','Color','r','LineWidth',1.5);
%hold on;
%plot(l1_norm3(1:iter3),'-','Color','m','LineWidth',1.5);

%legend('prox\_grad','dis\_prox\_grad','eq-con\_dis\_prox\_grad','FontSize',14,'Location','best');
legend('近接勾配法によるRPCA(既存法)','分散RPCA:極大クリーク5(提案法)','分散RPCA:極大クリーク10(提案法)','FontSize',24,'Location','best');
%legend('近接勾配法によるRPCA(既存法)','分散RPCA:極大クリーク5(提案法)','分散RPCA:極大クリーク10(提案法)','分散RPCA:極大クリーク7(提案法)','FontSize',24,'Location','best');
xlabel('反復回数k', 'FontSize', 14);
ylabel('l1 norm', 'FontSize', 14);
set(gca, 'FontSize', 20);

figure(6);
set(gca, 'FontSize', 20);
semilogy(l1_norm(1:iter),'-','Color','g','LineWidth',1.5);
hold on;
semilogy(l1_norm1(1:iter1),'-','Color','b','LineWidth',1.5);
hold on;
semilogy(l1_norm2(1:iter2),'-','Color','r','LineWidth',1.5);
%hold on;
%semilogy(l1_norm3(1:iter3),'-','Color','m','LineWidth',1.5);
legend('近接勾配法によるRPCA(既存法)','分散RPCA:極大クリーク5(提案法)','分散RPCA:極大クリーク10(提案法)','FontSize',24,'Location','best');
%legend('近接勾配法によるRPCA(既存法)','分散RPCA:極大クリーク5(提案法)','分散RPCA:極大クリーク10(提案法)','分散RPCA:極大クリーク7(提案法)','FontSize',24,'Location','best');
xlabel('反復回数k', 'FontSize', 14);
ylabel('l1 norm', 'FontSize', 14);
set(gca, 'FontSize', 20);


%{
prox_grad_data = load('C:\Users\admin\Documents\実験結果\prox_grad_image\prox_grad_data.mat');
dis_prox_grad1_data = load('C:\Users\admin\Documents\実験結果\result_data_5\dis_prox_grad_data.mat');
dis_prox_grad2_data = load('C:\Users\admin\Documents\実験結果\result_data_10\dis_prox_grad_data.mat');
dis_prox_grad3_data = load('C:\Users\admin\Documents\実験結果\result_data_7\dis_prox_grad_data.mat');

error = prox_grad_data.error;
error1 = dis_prox_grad1_data.error;
error2 = dis_prox_grad2_data.error;
error3 = dis_prox_grad3_data.error;

iter = prox_grad_data.iter;
iter1 = dis_prox_grad1_data.iter;
iter2 = dis_prox_grad2_data.iter;
iter3 = dis_prox_grad3_data.iter;

%error = data.error;
%iter = data.iter;

time_sum = sum(prox_grad_data.time);
time1_sum = sum(dis_prox_grad1_data.time);
time2_sum = sum(dis_prox_grad2_data.time);
time3_sum = sum(dis_prox_grad3_data.time);

tEnd = prox_grad_data.tEnd;
tEnd1 = dis_prox_grad1_data.tEnd;
tEnd2 = dis_prox_grad2_data.tEnd;
tEnd3 = dis_prox_grad3_data.tEnd;


node_time1 = dis_prox_grad1_data.node_time;
node_time2 = dis_prox_grad2_data.node_time;
node_time3 = dis_prox_grad3_data.node_time;

clique_time1 = dis_prox_grad1_data.clique_time;
clique_time2 = dis_prox_grad2_data.clique_time;
clique_time3 = dis_prox_grad3_data.clique_time;

nuclear = prox_grad_data.nuclear_value;
nuclear1 = dis_prox_grad1_data.nuclear_value;
nuclear2 = dis_prox_grad2_data.nuclear_value;
nuclear3 = dis_prox_grad3_data.nuclear_value;

l1_norm = prox_grad_data.l1_value;
l1_norm1 = dis_prox_grad1_data.l1_value;
l1_norm2 = dis_prox_grad2_data.l1_value;
l1_norm3 = dis_prox_grad3_data.l1_value;

%set(gca, 'FontSize', 14);

figure(1);
set(gca, 'FontSize', 14);
plot(error(1:iter),'-','Color','g','LineWidth',1.5);
hold on;
plot(error1(1:iter1),'-','Color','b','LineWidth',1.5);
hold on;
plot(error2(1:iter2),'-','Color','r','LineWidth',1.5);
%hold on;
%plot(error3(1:iter3),'-','Color','m','LineWidth',1.5);

%legend('prox\_grad','dis\_prox\_grad','eq-con\_dis\_prox\_grad','FontSize',14,'Location','best');
legend('近接勾配法によるRPCA(既存法)','分散RPCA:極大クリーク5(提案法)','分散RPCA:極大クリーク10(提案法)','分散RPCA:極大クリーク7(提案法)','FontSize',24);
%legend('近接勾配法によるRPCA(既存法)','分散RPCA:極大クリーク5(提案法)','分散RPCA:極大クリーク10(提案法)','FontSize',24);
xlabel('Iteration', 'FontSize', 14);
ylabel('Error (Frobenius norm)', 'FontSize', 14);

figure(2);
semilogy(error(1:iter),'-','Color','g','LineWidth',1.5);
hold on;
semilogy(error1(1:iter1),'-','Color','b','LineWidth',1.5);
hold on;
semilogy(error2(1:iter2),'-','Color','r','LineWidth',1.5);
%hold on;
%semilogy(error3(1:iter3),'-','Color','m','LineWidth',1.5);
%legend('prox\_grad','dis\_prox\_grad','eq-con\_dis\_prox\_grad','FontSize',14,'Location','best');
legend('近接勾配法によるRPCA(既存法)','分散RPCA:極大クリーク5(提案法)','分散RPCA:極大クリーク10(提案法)','分散RPCA:極大クリーク7(提案法)','FontSize',24);
%legend('近接勾配法によるRPCA(既存法)','分散RPCA:極大クリーク5(提案法)','分散RPCA:極大クリーク10(提案法)','FontSize',24);
xlabel('Iteration');
ylabel('Error (Frobenius norm)');
%set(gca, 'FontSize', 20);



fprintf('sum time prox:%f, dis_prox1:%f, dis_prox2:%f, dis_prox3:%f\n',time_sum, time1_sum, time2_sum, time3_sum);
fprintf('ave time prox:%f, dis_prox1:%f, dis_prox2:%f, dis_prox3:%f\n',time_sum/iter, time1_sum/iter1, time2_sum/iter2, time3_sum/iter3);
fprintf('iteration prox:%d, dis_prox1:%d, dis_prox2:%d, dis_prox3:%d\n',iter, iter1, iter2, iter3);

fprintf('tEnd prox:%f, dis_prox1:%f, dis_prox2:%f, dis_prox3:%f\n',tEnd, tEnd1, tEnd2, tEnd3);

sum_node_time1 = 0;
sum_node_time2 = 0;
sum_node_time3 = 0;
for i = 1:length(node_time1)
    %fprintf('node %d\n dis_prox1:%f\n dis_prox2:%f \n',i,  sum(node_time1{i}),sum(node_time2{i}));
    %fprintf('average node %d\n dis_prox1:%f\n dis_prox2:%f \n',i,  sum(node_time1{i})/iter1,sum(node_time2{i})/iter2);
    sum_node_time1 = sum_node_time1 + sum(node_time1{i});
    sum_node_time2 = sum_node_time2 + sum(node_time2{i});
    sum_node_time3 = sum_node_time3 + sum(node_time3{i});

end
fprintf('node ave time dis_prox1:%f\n',  sum_node_time1/(iter1 * length(node_time1)));
fprintf('node ave time dis_prox2:%f\n',  sum_node_time2/(iter2 * length(node_time2)));
fprintf('node ave time dis_prox3:%f\n',  sum_node_time3/(iter3 * length(node_time3)));


sum_clique_time1 = 0;
sum_clique_time2 = 0;
sum_clique_time3 = 0;
for i = 1:length(clique_time1)
    %fprintf('clique %d\n dis_prox1:%f\n',i,  sum(clique_time1{i}));
    %fprintf('average clique %d\n dis_prox1:%f\n',i,  sum(clique_time1{i})/iter1);
    sum_clique_time1 = sum_clique_time1 + sum(clique_time1{i});
end

for i = 1:length(clique_time2)
    %fprintf('clique %d\n dis_prox2:%f\n',i,  sum(clique_time2{i}));
    %fprintf('average clique %d\n dis_prox2:%f\n',i,  sum(clique_time2{i})/iter2);
    sum_clique_time2 = sum_clique_time2 + sum(clique_time2{i});
end

for i = 1:length(clique_time3)
    %fprintf('clique %d\n dis_prox2:%f\n',i,  sum(clique_time2{i}));
    %fprintf('average clique %d\n dis_prox2:%f\n',i,  sum(clique_time2{i})/iter2);
    sum_clique_time3 = sum_clique_time3 + sum(clique_time3{i});
end

fprintf('clique ave time dis_prox1:%f\n',  sum_clique_time1/(iter1 * length(clique_time1)));
fprintf('clique ave time dis_prox2:%f\n',  sum_clique_time2/(iter2 * length(clique_time2)));
fprintf('clique ave time dis_prox3:%f\n',  sum_clique_time3/(iter3 * length(clique_time3)));


figure(3);
set(gca, 'FontSize', 20);
plot(nuclear(1:iter),'-','Color','g','LineWidth',1.5);
hold on;
plot(nuclear1(1:iter1),'-','Color','b','LineWidth',1.5);
hold on;
plot(nuclear2(1:iter2),'-','Color','r','LineWidth',1.5);
hold on;
plot(nuclear3(1:iter3),'-','Color','m','LineWidth',1.5);

%legend('prox\_grad','dis\_prox\_grad','eq-con\_dis\_prox\_grad','FontSize',14,'Location','best');
legend('近接勾配法によるRPCA(既存法)','分散RPCA:極大クリーク5(提案法)','分散RPCA:極大クリーク10(提案法)','分散RPCA:極大クリーク7(提案法)','FontSize',24,'Location','best');
xlabel('Iteration', 'FontSize', 14);
ylabel('Nuclear norm', 'FontSize', 14);

figure(4);
set(gca, 'FontSize', 20);
semilogy(nuclear(1:iter),'-','Color','g','LineWidth',1.5);
hold on;
semilogy(nuclear1(1:iter1),'-','Color','b','LineWidth',1.5);
hold on;
semilogy(nuclear2(1:iter2),'-','Color','r','LineWidth',1.5);
hold on;
semilogy(nuclear3(1:iter3),'-','Color','m','LineWidth',1.5);

legend('近接勾配法によるRPCA(既存法)','分散RPCA:極大クリーク5(提案法)','分散RPCA:極大クリーク10(提案法)','分散RPCA:極大クリーク7(提案法)','FontSize',24,'Location','best');
xlabel('Iteration', 'FontSize', 14);
ylabel('Nuclear norm', 'FontSize', 14);

figure(5);
set(gca, 'FontSize', 20);
plot(l1_norm(1:iter),'-','Color','g','LineWidth',1.5);
hold on;
plot(l1_norm1(1:iter1),'-','Color','b','LineWidth',1.5);
hold on;
plot(l1_norm2(1:iter2),'-','Color','r','LineWidth',1.5);
hold on;
plot(l1_norm3(1:iter3),'-','Color','m','LineWidth',1.5);

%legend('prox\_grad','dis\_prox\_grad','eq-con\_dis\_prox\_grad','FontSize',14,'Location','best');
legend('近接勾配法によるRPCA(既存法)','分散RPCA:極大クリーク5(提案法)','分散RPCA:極大クリーク10(提案法)','分散RPCA:極大クリーク7(提案法)','FontSize',24,'Location','best');
xlabel('Iteration', 'FontSize', 14);
ylabel('l1 norm', 'FontSize', 14);

figure(6);
set(gca, 'FontSize', 20);
semilogy(l1_norm(1:iter),'-','Color','g','LineWidth',1.5);
hold on;
semilogy(l1_norm1(1:iter1),'-','Color','b','LineWidth',1.5);
hold on;
semilogy(l1_norm2(1:iter2),'-','Color','r','LineWidth',1.5);
hold on;
semilogy(l1_norm3(1:iter3),'-','Color','m','LineWidth',1.5);

legend('近接勾配法によるRPCA(既存法)','分散RPCA:極大クリーク5(提案法)','分散RPCA:極大クリーク10(提案法)','分散RPCA:極大クリーク7(提案法)','FontSize',24,'Location','best');
xlabel('Iteration', 'FontSize', 14);
ylabel('l1 norm', 'FontSize', 14);
%}