function [cur_mfs, cur_b, mask,points_closed, num_ones] = cur_0709_v5(file_path)
% == Step 1: 加载二值矩阵 ==
mat_data = load(file_path);
%file_path = 'D_C1_R_4_45.mat';
M = mat_data.image;
M_binary = double(M>0.5);
%M_kernel = [-1 -1 -1; -1 8 -1; -1 -1 -1];
M_kernel = [0 -1 0; -1 4 -1; 0 -1 0];
edge_map = conv2(M_binary, M_kernel, 'same');
m_edges = edge_map > 0;
[y, x] = find(m_edges);

%%
b_points = [x,y];
%% 排序算法
P = bwperim(M_binary, 4);                 % 4连通外轮廓像素

[r0, c0] = find(P, 1, 'first');     % 起点（row, col）

boundary_rc = bwtraceboundary(M_binary, [r0, c0], 'N', 4);
b_points_ordered = [boundary_rc(:,2), boundary_rc(:,1)];

% === 保留交集，并保持在 b_points_ordered 中的顺序 ===
[common, ia] = intersect(b_points_ordered, b_points, 'rows', 'stable');
b_points = common;
%%
n=length(x);                  % # cloud data points
[~,D]=knnsearch([x y], [x,y],'k',2);
d_min=sum(D(:,2))/n;
lam=5/d_min;

%%%%%%%%%
kk=1; f=kk*ones(n,1);  %Dirichlet boundary condition 
DM1 = pdist2([x y], [x y]);
MFS=besselk(0,lam*DM1)+log(DM1);    MFS(DM1==0)=-log(lam/2)-0.57721566;
cond(MFS);
coe = MFS\f; 

%%%%%%%%%
step = 0.05;
eval_points = eval_generate_mesh(M_binary, step);  % [N, 2]
center_points = [x(:), y(:)];                      % [M, 2]
N = size(eval_points, 1);
u = zeros(N, 1);                                   % 输出初始化
tic;
parfor i = 1:N
    e_point = eval_points(i, :);                     % 当前采样点 [1, 2]

    % 使用 pdist2 替代手动计算距离
    DM_eval = pdist2(e_point, center_points);             % [1, M]

    % RBF 核函数计算
    G = besselk(0, lam * DM_eval) + log(DM_eval);            % [1, M]

    % 处理距离为 0 的奇异情况
    G(DM_eval == 0) = -log(lam/2) - 0.57721566;

    % 加权求和得到函数值
    u(i) = G * coe;                                % scalar
end


% 获取 X 和 Y 坐标的最大最小值
min_x = min(eval_points(:,1));
max_x = max(eval_points(:,1));
min_y = min(eval_points(:,2));
max_y = max(eval_points(:,2));

% 扩展 0.1 的边界
min_x = min_x - step;
max_x = max_x + step;
min_y = min_y - step;
max_y = max_y + step;


% 按步长生成网格
[x_grid, y_grid] = meshgrid(min_x:step:max_x, min_y:step:max_y);
x_range = min_x:step:max_x;
y_range = min_y:step:max_y;
w = length(x_range);  % 列数（横向点数）
h = length(y_range);  % 行数（纵向点数）


% 展平成点集 [N×2]
grid_points = [x_grid(:), y_grid(:)];

% 可选：显示信息
%fprintf('生成网格点数: %d\n', size(grid_points,1));
values = zeros(size(grid_points, 1), 1, 'double');
% 初始化
% 批量判断 eval_points 是否在 grid_points 中
% 设置容差
% tol = 1e-6;
% 
% % 构建 KD 树
tree = KDTreeSearcher(grid_points);
% 
% % 查找每个 eval_point 最近的 grid_point
[loc, dists] = knnsearch(tree, eval_points);


% 将 u 中的值填入 values 的对应位置
values(loc) = u;

values = reshape(values,h,w); 

C = contourc(x_grid(1,:), y_grid(:,1), values, [1,1]);  % 提取等值为1的等高线


contour_points = [];
i = 1;
while i < size(C, 2)
    level = C(1, i);            % 等高线的高度（应为1）
    num_points = C(2, i);       % 当前这条等高线包含的点数
    pts = C(:, i+1:i+num_points);  % 点坐标，2 × num_points
    contour_points = [contour_points, pts];  % 可选择收集所有线，也可选某一条
    i = i + num_points + 1;
end

% 转置成 [N, 2] 格式，第一列是 X，第二列是 
c_points_s = contour_points';

% 假设 c_points_s 是 N×2 的点集
k_points = c_points_s;
k_points_unique = unique(k_points, 'rows', 'stable');
%%
%% 输入：
% k_points_unique: [Nk×2]  % 大集合 (x,y)
% b_points       : [Nb×2]  % 查询中心集合 (x,y)
radius    = 1.5;           % 半径阈值
strict_lt = true;          % 严格 < 0.5（true）/ 含等号 false

% KD-tree（如无该工具箱，可换成下方 pdist2 方案）
Mdl = KDTreeSearcher(k_points_unique, 'Distance', 'euclidean');

result_points = zeros(0,2);          % 累积结果
groups = cell(size(b_points,1), 1);  % 每个 A 的排序结果（可选）
tic; 
for i = 1:size(b_points,1)
    A = b_points(i,:);

    % === 半径近邻查询 ===
    [idxCell, distCell] = rangesearch(Mdl, A, radius);
    idx = idxCell{1};
    d   = distCell{1};
    if strict_lt
        idx = idx(d < radius);
    end
    neigh = k_points_unique(idx, :);  % 近邻点

    % === 候选 = 近邻 ∪ {A}（可加一行组内去重更稳）===
    cand = [neigh; A];
    cand = unique(cand, 'rows', 'stable');  % 组内去重（可选但推荐）

    % === 关键：与 result_points 取交集并剔除（排序之前）===
    if ~isempty(result_points) && ~isempty(cand)
        cand = setdiff(cand, result_points, 'rows', 'stable');
    end
    if isempty(cand)
        groups{i} = cand;   % 本组无新增，跳过
        continue;
    end

    % === 极角排序（以 A 为参考；A 参与排序，不强制首位）===
    ang = atan2(cand(:,2) - A(2), cand(:,1) - A(1));
    [~, order] = sort(ang, 'ascend');
    pts_sorted = cand(order, :);

    % === 追加到总结果 ===
    result_points = [result_points; pts_sorted];
    groups{i} = pts_sorted;
end
elapsed = toc;   % 结束计时并返回耗时（秒）
fprintf('耗时: %.6f 秒\n', elapsed);
fprintf('完成：共 %d 组；合并后点数 %d。\n', numel(groups), size(result_points,1));



%%
points_closed = [result_points; result_points(1,:)];

% for i = 1:100000
%     points_closed = (points_closed(1:end-1,:) + points_closed(2:end,:)) / 2;
%     points_closed = [points_closed; points_closed(1,:)];   % 重新闭合
% end
points_closed = neighbourAverageCircshift(points_closed, 300000);

% 假设 points_closed 和 b_points 是您已经定义的点集
% 使用 curvature_three_points 计算曲率

cur_mfs = curvature_three_points(points_closed);
cur_b   = curvature_three_points(b_points);
disp(['文件 ', file_path, ...
      '  |  cur\_mfs: ', num2str(cur_mfs), ...
      '  |  cur\_b: ',  num2str(cur_b)]);

%%
%mask生成
bb = max(x)+0.5; aa = min(x)-0.5; cc = min(y)-0.5; dd = max(y )+0.5;
step_in = 0.5;

h = aa:step_in:bb; k = cc:step_in:dd;
% 步长计算
step_h = (bb - aa) / 0.5;
step_k = (dd - cc) / 0.5;

[X_mask, Y_mask] = meshgrid(h,k);
eval_points_mask = [X_mask(:), Y_mask(:)];
DM_mask = pdist2([X_mask(:) Y_mask(:)], [x y]);
mfs_mask = besselk(0,lam*DM_mask)+log(DM_mask); mfs_mask(DM_mask==0)=-log(lam/2)-0.57721566;
u_mask=mfs_mask*coe;


indside = (u_mask<=1.0001);

points_inside=[eval_points_mask(indside,1) eval_points_mask(indside,2)];

tol = 1e-6;

% 判断是否为整数：对每个分量取 mod 1 后判断是否接近 0
is_row_int = abs(mod(points_inside(:,1), 1)) < tol;
is_col_int = abs(mod(points_inside(:,2), 1)) < tol;

% 两个分量都为整数
is_both_int = is_row_int & is_col_int;

% 筛选出整数点
points_int = points_inside(is_both_int, :);

%构造二值图(正确的)
mask = zeros(512, 512);
linear_idx = sub2ind([512, 512], points_int(:,2), points_int(:,1));
mask(linear_idx) = 1;

diff_matrix = abs(M_binary - mask);
num_ones = sum(diff_matrix(:) == 1);
disp(['文件 ', file_path, ' 不一致的点数：', num2str(num_ones)]);

end
function mean_curvature = curvature_three_points(points)
% 三点共圆曲率（等臂法）  
% 对每个顶点 B：
%   1. 先取它的前点 A、后点 C，求 |AB| 和 |BC|。
%   2. 若两臂长度不同，则在较长那一侧沿直线内插一个点 P，使 |BP| = min(|AB|,|BC|)。
%   3. 用 {A,B,P} 或 {P,B,C} 三点求曲率，可减弱非均匀采样带来的偏差。
%
% points : [N×2] 离散点（顺序任意）
% is_closed : true/false  是否闭合曲线
% kappa  : [N×1] 每点曲率（开曲线首尾为 NaN）
% https://www.kurims.kyoto-u.ac.jp/~kyodo/kokyuroku/contents/pdf/1111-16.pdf
    %% ---------- 1. 极角排序，保证连通 ----------
    

    N = size(points, 1);
    kappa = nan(N, 1);
    
    for i = 1:N
        if i == 1
        % 索引为1：左邻为点集的最后一个点，右邻为下一个点
            prev_point = points(end,:);  % 最后一个点
            next_point = points(i+1,:);  % 下一个点
        elseif i == N
        % 索引为最后：左邻为前一个点，右邻为第一个点
            prev_point = points(i-1,:);  % 前一个点
            next_point = points(1,:);    % 第一个点
        else
        % 其他索引：左邻为前一个点，右邻为下一个点
            prev_point = points(i-1,:);  % 前一个点
            next_point = points(i+1,:);  % 下一个点
        end
        A = prev_point;
        B = points(i,:);
        C = next_point;

        % --------- 3. 求两臂长度 ----------
        d_left  = norm(B - A);   % |AB|
        d_right = norm(C - B);   % |BC|

        % --------- 4. 在较长一侧内插等长点 ----------
        if d_left > d_right + eps        % 左边长
            ratio = d_right / d_left;    % < 1
            A = B + ratio*(A - B);       % 新 A 点
        elseif d_right > d_left + eps    % 右边长
            ratio = d_left / d_right;
            C = B + ratio*(C - B);       % 新 C 点
        end
        % 若两臂近似等长，则直接使用原 A、C

        % --------- 5. 三点共圆求曲率 ----------
        a = norm(B - C);   % 边长
        b = norm(C - A);
        c = norm(A - B);
        s = (a+b+c)/2;
        area  = sqrt(s*(s-a)*(s-b)*(s-c));
        if area < eps
            kappa(i) = 0;              % 共线
        else
            kappa(i) = abs(((4*area) / (a*b*c)));
        end
    end
    mean_curvature = mean(kappa, 'omitnan');
end
%%
function Pc = neighbourAverageCircshift(Pc, k)
% 用 circshift 把切片+拼接改成一次环移，结果与原方法逐点相同
    uniq = Pc(1:end-1,:);        % 先去掉最后那个重复点
    for i = 1:k
        uniq = 0.5 * (uniq + circshift(uniq, -1, 1));
    end
    Pc = [uniq; uniq(1,:)];      % 重新闭合
end
