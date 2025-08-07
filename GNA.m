function [best_solution, best_value, curve] = GNA(obj_func, dim, pop_size, max_iter, lb, ub,alpha0, beta0, gamma0, inertia0);
    % 初始化算法参数
  %  alpha0 = 0.3;    % 导航权重初始值（磁导航强度）
   % beta0 = 0.3;     % 地标引导权重初始值
    %gamma0 = 0.2;    % 扰动强度初始值（湍流）
    %inertia0 = 0.9;  % 惯性权重初始值（速度影响比例）

    curve = zeros(1, max_iter); % 用于存储每代最优值的变化曲线

    % 定义概率分布函数，用于产生随机扰动
    cauchy = @(n,d) tan(pi * (rand(n,d)-0.5));              % 柯西分布扰动
    levy = @(n,d) (randn(n,d) .* (1 ./ abs(randn(n,d)).^(1/1.5)));  %  Lévy飞行分布扰动

    % 初始化种群位置，随机均匀分布在上下边界之间
    X = rand(pop_size, dim) .* (ub - lb) + lb;

    % 初始化速度矩阵为零
    V = zeros(pop_size, dim);

    % 初始化适应度数组
    fitness = zeros(pop_size, 1);

    % 计算初始种群适应度（目标函数值）
    for i = 1:pop_size
        fitness(i) = obj_func(X(i,:));
    end

    % 找出初始最优个体和其适应度
    [best_value, idx] = min(fitness);
    best_solution = X(idx,:);

    % 保存当前的精英解
    elite = best_solution;

    % 迭代优化主循环
    for iter = 1:max_iter
        % 随迭代次数动态衰减各权重参数
        alpha = alpha0 * (1 - iter / max_iter);    % 导航权重递减
        beta  = beta0  * (1 - iter / max_iter);    % 地标引导权重递减
        gamma = gamma0 * exp(-10 * iter / max_iter); % 扰动强度指数衰减
        inertia = inertia0 * (1 - iter / max_iter);  % 惯性权重递减

        % 按适应度升序排序，找到前三优个体位置（alpha, beta, delta代表）
        [~, idx_sort] = sort(fitness);
        alpha_pos = X(idx_sort(1), :);
        beta_pos  = X(idx_sort(2), :);
        delta_pos = X(idx_sort(3), :);

        % 计算整个种群的位置均值，用于引导群体协同移动
        group_mean = mean(X);

        % 更新种群每个个体的位置和速度
        for i = 1:pop_size
            % 1. 导航引导项：朝向当前最优解的随机梯度
            grad = rand(1,dim) .* (best_solution - X(i,:));
            nav = alpha * grad;

            % 2. 地标引导项：三个最优个体对当前个体的位置修正
            A1 = rand(1,dim); A2 = rand(1,dim); A3 = rand(1,dim);
            D1 = A1 .* (alpha_pos - X(i,:));
            D2 = A2 .* (beta_pos  - X(i,:));
            D3 = A3 .* (delta_pos - X(i,:));
            corr = beta * (D1 + D2 + D3) / 3;

            % 3. 精英个体、群体均值和磁场引导的综合方向调整
            elite_dir = 0.1 * rand(1,dim) .* (elite - X(i,:));
            group_dir = 0.1 * rand(1,dim) .* (group_mean - X(i,:));
            magnetic_dir = 0.2 * rand(1,dim) .* (elite - X(i,:));

            % 4. 更新速度，结合惯性、导航、地标引导和各种方向调整
            V(i,:) = inertia * V(i,:) + nav + corr + elite_dir + group_dir + magnetic_dir;

            % 5. 混合扰动机制（柯西分布、高斯分布和Lévy飞行随机扰动）
            p = rand;
            if p < 1/3
                turbulence = gamma * cauchy(1, dim);
            elseif p < 2/3
                turbulence = gamma * randn(1, dim);
            else
                turbulence = gamma * levy(1, dim);
            end

            % 6. 位置更新 = 当前位置 + 速度 + 扰动
            X(i,:) = X(i,:) + V(i,:) + turbulence;

            % 7. 边界处理，确保位置在上下限内
            X(i,:) = max(min(X(i,:), ub), lb);

            % 8. 计算新的适应度
            fit = obj_func(X(i,:));
            fitness(i) = fit;

            % 9. 更新全局最优
            if fit < best_value
                best_value = fit;
                best_solution = X(i,:);
            end
        end

        % 精英扰动（局部搜索）：用柯西扰动对精英个体微调
        local = elite + gamma * cauchy(1, dim);
        local = max(min(local, ub), lb);
        val = obj_func(local);
        if val < best_value
            best_value = val;
            best_solution = local;
        end

        % 更新精英个体和记录最优曲线
        elite = best_solution;
        curve(iter) = best_value;
    end
end
