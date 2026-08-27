function all_band_pts = eval_generate_mesh(M_binary, step)
[H, W] = size(M_binary);

% 所有采样点汇总
all_band_pts = [];

% 遍历所有 2×2 子格
for i = 1:H-1
    for j = 1:W-1
        % 子格
        subgrid = M_binary(i:i+1, j:j+1);

        % 角点值
        lt = subgrid(1,1);  % 左上
        rt = subgrid(1,2);  % 右上
        lb = subgrid(2,1);  % 左下
        rb = subgrid(2,2);  % 右下

        % 原始坐标（左上角点）
        x = j;
        y = i;

        % 调用采样函数
        band_pts = eval_generate_mesh_format(lt, rt, lb, rb, x, y, 0.4, 0.6, step);
        
        % 若有采样点，追加进总表
        if ~isempty(band_pts)
            all_band_pts = [all_band_pts; band_pts];
        end
    end
end
end


