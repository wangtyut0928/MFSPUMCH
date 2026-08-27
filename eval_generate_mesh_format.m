function band_pts_unique = eval_generate_mesh_format(lt, rt, lb, rb,x, y, d, f, step)

    % 构建固定步长的点集 qw
    [X, Y] = meshgrid(x:step:x+1, y:step:y+1);
    qw = [X(:), Y(:)];

    % 构建 grid 和坐标字典
    grid = [lt rt; lb rb];
    coords = containers.Map;
    coords('00') = [x, y];
    coords('01') = [x+1, y];
    coords('10') = [x, y+1];
    coords('11') = [x+1, y+1];

    % 分类点
    points_1 = {}; points_0 = {};
    for i = 0:1
        for j = 0:1
            key = sprintf('%d%d', i, j);
            pt = coords(key);
            if grid(i+1,j+1) == 1
                points_1{end+1} = pt;
            else
                points_0{end+1} = pt;
            end
        end
    end

    % 默认空
    band_pts = [];

    % === Case: 两个1，两个0 ===
    if length(points_1) == 2 && length(points_0) == 2
        A = points_1{1}; B = points_1{2};
        AB = B - A; L = norm(AB);
        if L == 0, return; end
        AB_unit = AB / L;

        % 垂线方向
        N = ([0 -1; 1 0] * AB_unit')';  % 得到与 AB_unit 同方向的单位垂直向量 % 垂直单位向量

        % 点到 AB 的投影距离
        vec_to_A = qw - A;        % 所有点 - A
        proj_main = vec_to_A * AB_unit';    % 沿 AB 投影
        proj_perp = vec_to_A * N';          % 垂直方向投影

        % 只保留主方向上在 [0, L] 且垂直方向在 [-d, d] 范围内的点
        mask = proj_main >= 0 & proj_main <= L & abs(proj_perp) <= d;
        band_pts = qw(mask, :);

    % === Case: 对角线方向，三个1一个0 ===
    elseif length(points_1) == 3 && length(points_0) == 1
        found = false;
        diag_pairs = {
        {[0,0], [1,1]};
        {[1,1], [0,0]};
        {[0,1], [1,0]};
        {[1,0], [0,1]};
    };
        for i = 1:length(diag_pairs)
        a = diag_pairs{i}{1}; b = diag_pairs{i}{2};
        if grid(a(1)+1, a(2)+1)==1 && grid(b(1)+1, b(2)+1)==1
            A = coords(sprintf('%d%d', a(1), a(2)));
            B = coords(sprintf('%d%d', b(1), b(2)));
            AB = B - A; L = norm(AB);
            if L == 0, return; end
            AB_unit = AB / L;

            % 用 AB 的中点 和 0 点确定偏移方向（只采样一侧）
            center = (A + B) / 2;
            zero = points_0{1};
            N = zero - center;
            if norm(N) == 0, return; end
            N_unit = N / norm(N);

            % 将 qw 中的点投影到 AB / N_unit 坐标系
            vec_to_A = qw - A;
            proj_main = vec_to_A * AB_unit';
            proj_perp = vec_to_A * N_unit';

            % 保留 [0, L] 主方向区间，且 proj_perp ∈ [0, d]
            mask = proj_main >= 0 & proj_main <= L & proj_perp >= 0 & proj_perp <= d;
            band_pts = qw(mask, :);
            found = true;
            break;
        end
    end

    if lt == 1 && rt == 1 && lb == 1 && rb == 0
       start = coords('10');
       x0 = start(1);
       y0 = start(2);

        % 横向采样范围：往右
       x_range = x0 : step : (x0 + d);

        % 纵向采样范围：往下
       y_range = y0 : step : (y0 + d);

        % 生成采样点网格
       [X, Y] = meshgrid(x_range, y_range);
       sampled_points = [X(:), Y(:)];

       % 显示添加前的大小
       %fprintf('添加前 band_pts 的大小为: %d 行 %d 列\n', size(band_pts, 1), size(band_pts, 2));

        % 执行添加操作
       band_pts = [band_pts; sampled_points];

        % 显示添加后的大小
       %fprintf('添加后 band_pts 的大小为: %d 行 %d 列\n', size(band_pts, 1), size(band_pts, 2));

       start2 = coords('01');
       x1 = start2(1);
       y1 = start2(2);

       % 横向采样范围：同样往右
       x_range2 = x1 : step : (x1 + d);

       % 纵向采样范围：往上（y 减小）
       y_range2 = y1 : step : (y1 + d);

       [X2, Y2] = meshgrid(x_range2, y_range2);
       sampled_points2 = [X2(:), Y2(:)];
       % 添加到 band_pts 中
       band_pts = [band_pts; sampled_points2];
    end
    if lt == 1 && rt == 0 && lb == 1 && rb == 1
       start = coords('00');
       x0 = start(1);
       y0 = start(2);

        % 横向采样范围：往右
       x_range = x0 : step : (x0 + d);


        
       y_range = y0 : -step : (y0 - d);


        % 生成采样点网格
       [X, Y] = meshgrid(x_range, y_range);
       sampled_points = [X(:), Y(:)];

       % 显示添加前的大小
       %fprintf('添加前 band_pts 的大小为: %d 行 %d 列\n', size(band_pts, 1), size(band_pts, 2));

        % 执行添加操作
       band_pts = [band_pts; sampled_points];

        % 显示添加后的大小
       %fprintf('添加后 band_pts 的大小为: %d 行 %d 列\n', size(band_pts, 1), size(band_pts, 2));

       start2 = coords('11');
       x1 = start2(1);
       y1 = start2(2);

       % 横向采样范围：同样往右
       x_range2 = x1 : step : (x1 + d);
       y_range2 = y1 : -step : (y1 - d);

       [X2, Y2] = meshgrid(x_range2, y_range2);
       sampled_points2 = [X2(:), Y2(:)];
       % 添加到 band_pts 中
       band_pts = [band_pts; sampled_points2];
    end
    if lt == 0 && rt == 1 && lb == 1 && rb == 1
       start = coords('10');
       x0 = start(1);
       y0 = start(2);

        % 横向采样范围：往右
       x_range = x0 : -step : (x0 - d);
       y_range = y0 : -step : (y0 - d);

        % 生成采样点网格
       [X, Y] = meshgrid(x_range, y_range);
       sampled_points = [X(:), Y(:)];

       % 显示添加前的大小
       %fprintf('添加前 band_pts 的大小为: %d 行 %d 列\n', size(band_pts, 1), size(band_pts, 2));

        % 执行添加操作
       band_pts = [band_pts; sampled_points];

        % 显示添加后的大小
       %fprintf('添加后 band_pts 的大小为: %d 行 %d 列\n', size(band_pts, 1), size(band_pts, 2));

       start2 = coords('01');
       x1 = start2(1);
       y1 = start2(2);

       % 横向采样范围：同样往右
       x_range2 = x1 : -step : (x1 - d);
       y_range2 = y1 : -step : (y1 - d);

       [X2, Y2] = meshgrid(x_range2, y_range2);
       sampled_points2 = [X2(:), Y2(:)];
       % 添加到 band_pts 中
       band_pts = [band_pts; sampled_points2];
    end
    if lt == 1 && rt == 1 && lb == 0 && rb == 1
       start = coords('00');
       x0 = start(1);
       y0 = start(2);

        % 横向采样范围：往右
       x_range = x0 : -step : (x0 - d);
       y_range = y0 : step : (y0 + d);

        % 生成采样点网格
       [X, Y] = meshgrid(x_range, y_range);
       sampled_points = [X(:), Y(:)];

       % 显示添加前的大小
       %fprintf('添加前 band_pts 的大小为: %d 行 %d 列\n', size(band_pts, 1), size(band_pts, 2));

        % 执行添加操作
       band_pts = [band_pts; sampled_points];

        % 显示添加后的大小
       %fprintf('添加后 band_pts 的大小为: %d 行 %d 列\n', size(band_pts, 1), size(band_pts, 2));

       start2 = coords('11');
       x1 = start2(1);
       y1 = start2(2);

       % 横向采样范围：同样往右
       x_range2 = x1 : -step : (x1 - d);
       y_range2 = y1 : step : (y1 + d);


       [X2, Y2] = meshgrid(x_range2, y_range2);
       sampled_points2 = [X2(:), Y2(:)];
       % 添加到 band_pts 中
       band_pts = [band_pts; sampled_points2];
    end


        if ~found, band_pts = []; 
        end
    else
        band_pts = [];
    end
band_pts_unique = unique(band_pts, 'rows');


end
