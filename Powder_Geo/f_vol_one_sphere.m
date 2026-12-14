cell_size = 5e-6; 
reso = 1e-6; 
number_in_cell = (cell_size/reso)^3; 
 
% 球体参数 
centre = [0.000114 0.000192 -0.000112]; 
radius = 0.000008; 
 
% 生成球体内的点阵坐标 
x_cube_adapted = (centre(1) - radius + reso/2):reso:(centre(1) + radius - reso/2); 
y_cube_adapted = (centre(2) - radius + reso/2):reso:(centre(2) + radius - reso/2); 
z_cube_adapted = (centre(3) - radius + reso/2):reso:(centre(3) + radius - reso/2); 
 
% 生成三维网格 
[X, Y, Z] = ndgrid(x_cube_adapted, y_cube_adapted, z_cube_adapted); 
 
% 计算点是否在球体内 
distance_sq = (X - centre(1)).^2 + (Y - centre(2)).^2 + (Z - centre(3)).^2; 
is_inside = distance_sq <= radius^2; 
 
% 计算包围盒边界 
box_xyz_Min = [ 
    floor(min(x_cube_adapted)/cell_size)*cell_size, 
    floor(min(y_cube_adapted)/cell_size)*cell_size, 
    floor(min(z_cube_adapted)/cell_size)*cell_size 
]; 
box_xyz_Max = [ 
    ceil(max(x_cube_adapted)/cell_size)*cell_size, 
    ceil(max(y_cube_adapted)/cell_size)*cell_size, 
    ceil(max(z_cube_adapted)/cell_size)*cell_size 
]; 
 
% 生成子盒子边界 
x_edges = box_xyz_Min(1):cell_size:box_xyz_Max(1); 
y_edges = box_xyz_Min(2):cell_size:box_xyz_Max(2); 
z_edges = box_xyz_Min(3):cell_size:box_xyz_Max(3); 
 
% 坐标离散化 
X_flat = X(:); Y_flat = Y(:); Z_flat = Z(:); 
[~,~,bin_x] = histcounts(X_flat, x_edges); 
[~,~,bin_y] = histcounts(Y_flat, y_edges); 
[~,~,bin_z] = histcounts(Z_flat, z_edges); 
 
% 统计有效点 

linear_indices = sub2ind([length(x_edges)-1, length(y_edges)-1, length(z_edges)-1],... 
                   bin_x, bin_y, bin_z); 
 

counts = accumarray(linear_indices, is_inside(:),...
         [(length(x_edges)-1) * (length(y_edges)-1)* (length(z_edges)-1), 1]);
counts = reshape(counts, length(x_edges)-1, length(y_edges)-1, length(z_edges)-1);
 
% 计算体积分数 
f_Vol = counts / number_in_cell; 
 
% 输出结果 
sub_boxes = struct(); 
idx = 1; 
for i = 1:size(counts,1) 
    for j = 1:size(counts,2) 
        for k = 1:size(counts,3) 
            sub_boxes(idx).xyz_Min = [x_edges(i), y_edges(j), z_edges(k)]; 
            sub_boxes(idx).xyz_Max = [x_edges(i+1), y_edges(j+1), z_edges(k+1)]; 
            sub_boxes(idx).f_Vol = f_Vol(i,j,k); 
            idx = idx + 1; 
        end 
    end 
end 
 
% 显示部分结果（示例） 
disp('First sub-box info:'); 
disp(sub_boxes(6)); 