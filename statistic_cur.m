input_folder = 'example_origin';  % 源.mat文件夹
output_root = 'example_new_mask';
point_output_root = 'example_mfs_b_points';
pic_output_root = 'example_pic';% 保存输出的总文件夹
if ~exist(output_root, 'dir')
    mkdir(output_root);
end

if ~exist(point_output_root, 'dir')
    mkdir(point_output_root);
end

if ~exist(pic_output_root, 'dir')
    mkdir(pic_output_root);
end


files = dir(fullfile(input_folder, '*.mat'));

% 用于统计
all_cur_mfs = [];
all_cur_b = [];
all_diff_count = [];

for i = 1:length(files)
    filename = files(i).name;
    file_path = fullfile(input_folder, filename);
    name_no_ext = erase(filename, '.mat');  % 去掉扩展名
    
    try
        % 调用函数
        %[cur_mfs, cur_b, mask, diff_count] = cur_0709(file_path);
        [cur_mfs, cur_b, mask, boundary_points] = cur_0709_v5(file_path);
        %[cur_lei, cur_b,mask] = test0717(file_path);
        % 保存 mask 到文件夹
        
        save(fullfile(output_root, [name_no_ext, '.mat']), 'mask');
        save(fullfile(point_output_root, [name_no_ext, '.mat']), 'boundary_points');
        %%
        % 创建不可见图形
        fig = figure('Visible', 'off');
        imshow(mask, []);          % 显示为黑白图
        colormap(gray);            % 灰度映射
        hold on;
        
        % 绘制 boundary_points
        plot(boundary_points(:,1), boundary_points(:,2), 'r-', 'LineWidth', 1.5);
        plot(boundary_points(:,1), boundary_points(:,2), 'ro', 'MarkerSize', 1, 'MarkerFaceColor', 'r');
        
        hold off;
        
        % 保存到文件
        save_path = fullfile(pic_output_root, [name_no_ext, '.png']);
        exportgraphics(gca, save_path);  % 高质量保存图像
        
        close(fig);  % 关闭图形
        % 保存三个值到 stat 文件
        txt_path = fullfile(output_root, ['stat_' name_no_ext '.txt']);
        fid = fopen(txt_path, 'w');
        fprintf(fid, 'cur_mfs = %.6f\n', cur_mfs);
        fprintf(fid, 'cur_b   = %.6f\n', cur_b);
        %fprintf(fid, 'diff_count = %d\n', diff_count);
        fclose(fid);

        % 累加统计值
        all_cur_mfs(end+1) = cur_mfs;
        all_cur_b(end+1) = cur_b;
        %all_diff_count(end+1) = diff_count;

    catch ME
        fprintf('文件 %s 处理失败: %s\n', filename, ME.message);
    end
end

% == 最终统计并保存 ==
mean_cur_mfs = mean(all_cur_mfs);
mean_cur_b = mean(all_cur_b);
%mean_diff_count = mean(all_diff_count);

% 显示
fprintf('\n=== 统计平均值 ===\n');
fprintf('mean(cur_mfs) = %.6f\n', mean_cur_mfs);
fprintf('mean(cur_b)   = %.6f\n', mean_cur_b);
%fprintf('mean(diff_count) = %.2f\n', mean_diff_count);

% 保存统计结果
summary_path = fullfile(output_root, 'summary_stats.txt');
fid = fopen(summary_path, 'w');
fprintf(fid, 'mean(cur_mfs) = %.6f\n', mean_cur_mfs);
fprintf(fid, 'mean(cur_b)   = %.6f\n', mean_cur_b);
%fprintf(fid, 'mean(diff_count) = %.2f\n', mean_diff_count);
fclose(fid);
