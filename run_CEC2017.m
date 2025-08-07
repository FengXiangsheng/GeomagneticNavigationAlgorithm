clc; clear; close all;

%% 参数设置
nPop = 50;
Max_iter = 500;
dim = 10;
runs = 30;

Function_name = 30;
[lb, ub, dim, fobj] = Get_Functions_cec2017(Function_name, dim);

alg_names = {'GNA','WOA','TOC','PO','FGO','GGO','LCA'};
num_algs = numel(alg_names);
results = zeros(num_algs, runs); % 每个算法每次运行的最终最优值

fprintf('Running %d algorithms × %d times on F%d (dim = %d)...\n\n', num_algs, runs, Function_name, dim);

%% 多次运行每个算法，记录第一次收敛曲线
for r = 1:runs
    fprintf('Run %d / %d\n', r, runs);

    % --- GNA
    [~, best_value, GNA_curve] = GNA(fobj, dim, nPop, Max_iter, lb, ub);
    results(1, r) = best_value;

    % --- WOA
    [Best_score, ~, WOA_curve] = WOA(nPop, Max_iter, lb, ub, dim, fobj);
    results(2, r) = Best_score;

    % --- TOC
    [TornadoCost, ~, TOC_curve] = TOC(nPop, Max_iter, lb, ub, dim, fobj);
    results(3, r) = TornadoCost;

    % --- PO
    [Best_score,~,PO_curve,~, ~, ~] = PO(nPop, Max_iter, lb, ub, dim, fobj);
    results(4, r) = Best_score;

    % --- FGO
    [Gb_Fit, ~, FGO_curve] = FGO(nPop, Max_iter, lb, ub, dim, fobj);
    results(5, r) = Gb_Fit;

    % --- GGO
    [~, ggo_Best_score, GGO_curve] = GGO(nPop, Max_iter, lb, ub, dim, fobj);
    results(6, r) = ggo_Best_score;

    % --- LCA
    [Tumor_Energy, ~, LCA_curve] = LCA(nPop, Max_iter, lb, ub, dim, fobj);
    results(7, r) = Tumor_Energy;
end

%% 统计性能指标 + p值
stats = zeros(num_algs, 4); % min, max, mean, std
p_values = zeros(num_algs, 1); % Wilcoxon秩和检验（相对于GNA）

for i = 1:num_algs
    data = results(i, :);
    stats(i,1) = min(data);
    stats(i,2) = max(data);
    stats(i,3) = mean(data);
    stats(i,4) = std(data);

    if i ~= 1
        p_values(i) = ranksum(results(1,:), data); % 与 GNA 对比
    else
        p_values(i) = NaN;
    end
end

%% 表格输出
T = table(alg_names', stats(:,1), stats(:,2), stats(:,3), stats(:,4), p_values, ...
    'VariableNames', {'Algorithm','Min','Max','Mean','Std','p_value_vs_GNA'});

disp('结果统计表格：');
disp(T);

%% 保存为 Excel 文件
filename = ['CEC2017_F' num2str(Function_name) '_Dim' num2str(dim) '_Results.xlsx'];
writetable(T, filename);
fprintf('结果已保存至：%s\n', filename);

%% 收敛曲线图（取第一次）
%% plot
figure('Position',[400 200 300 250])
semilogy(GNA_curve,'Color','r','Linewidth',2)
hold on
semilogy(WOA_curve,'Color','k','Linewidth',2)
hold on
semilogy(TOC_curve,'Color','b','Linewidth',2)
hold on
semilogy(PO_curve,'Color','c','Linewidth',2)
hold on
semilogy(FGO_curve,'Color','y','Linewidth',2)
hold on
semilogy(GGO_curve,'Color','g','Linewidth',2)
hold on
semilogy(LCA_curve,'Color','m','Linewidth',2)


%     plot(cg_curve,'Color','r','Linewidth',1)
title(['F' num2str(Function_name) '(Dim = ' num2str(dim) ')'],'FontSize', 14, 'FontWeight', 'bold')
xlabel('Iteration','FontSize', 12, 'FontWeight', 'bold');
ylabel('Best score','FontSize', 12, 'FontWeight', 'bold');
grid on
legend('GNA','WOA','TOC','PO','FGO','GGO','LCA') 
box on
set(gcf,'position',[300,300,500,500])

