%% 参数初始化
cell_size = 5e-6; 
reso = 1e-6; 
number_in_cell = (cell_size/reso)^3;
boxMap = containers.Map('KeyType', 'char', 'ValueType', 'double'); % 初始化存储结构
cube_x_min = -7.5e-5;
cube_x_max = 7.5e-4;
cube_y_min = 0;
cube_y_max = 15e-5;
cube_z_min = -7.5e-5;
cube_z_max = 7.5e-5;
%% 解析setFieldsDict文件
filename = 'FieldsDataBox0304.txt';
content = fileread(filename);

% 正则表达式提取所有sphereToCell块
sphere_blocks = regexp(content, 'sphereToCell\s*{([^}]*)}', 'tokens');
spheres = struct('centre', [], 'radius', []);

for i = 1:length(sphere_blocks)
    block = sphere_blocks{i}{1};
    
    % 提取中心坐标
    centre_match = regexp(block, 'centre\s*\(([^)]*)\)', 'tokens');
    spheres(i).centre = sscanf(centre_match{1}{1}, '%f %f %f')';
    
    % 提取半径
    radius_match = regexp(block, 'radius\s*([^;]*)', 'tokens');
    spheres(i).radius = sscanf(radius_match{1}{1}, '%f');
end

%% 创建输出文件
output_filename = 'box_output_contact_on_150_0306.txt';
fid = fopen(output_filename, 'w');
fprintf(fid, 'FoamFile\n{\n    version     2.0;\n    format      ascii;\n}\n\n');
fprintf(fid, 'regions\n(\n');

%% 主处理循环
alpha_total = 0;
for sph_idx = 1:length(spheres)
    sph_idx
    % 当前球体参数
    centre = spheres(sph_idx).centre;
    radius = spheres(sph_idx).radius;
    
    %% 生成点阵网格
    x_range = (centre(1) - radius + reso/2) : reso : (centre(1) + radius - reso/2);
    y_range = (centre(2) - radius + reso/2) : reso : (centre(2) + radius - reso/2);
    z_range = (centre(3) - radius + reso/2) : reso : (centre(3) + radius - reso/2);
    
    if isempty(x_range) || isempty(y_range) || isempty(z_range)
        continue;  % 跳过无效球体
    end
    
    [X, Y, Z] = ndgrid(x_range, y_range, z_range);
    
    %% 计算包含关系
    is_inside = (X - centre(1)).^2 + (Y - centre(2)).^2 + (Z - centre(3)).^2 <= radius^2;
    
    %% 计算包围盒
    box_min = floor([min(x_range), min(y_range), min(z_range)] / cell_size) * cell_size;
    box_max = ceil([max(x_range), max(y_range), max(z_range)] / cell_size) * cell_size;
    
    %% 生成子盒子结构
    x_edges = box_min(1):cell_size:box_max(1);
    y_edges = box_min(2):cell_size:box_max(2);
    z_edges = box_min(3):cell_size:box_max(3);
    
    %% 统计点分布
    [~,~,bin_x] = histcounts(X(:), x_edges);
    [~,~,bin_y] = histcounts(Y(:), y_edges);
    [~,~,bin_z] = histcounts(Z(:), z_edges);
    
    valid = (bin_x > 0) & (bin_y > 0) & (bin_z > 0);
    lin_idx = sub2ind([length(x_edges)-1, length(y_edges)-1, length(z_edges)-1],...
                    bin_x(valid), bin_y(valid), bin_z(valid));
    
    counts = accumarray(lin_idx, is_inside(valid),...
             [(length(x_edges)-1)*(length(y_edges)-1)*(length(z_edges)-1), 1]);
    counts = reshape(counts, length(x_edges)-1, length(y_edges)-1, length(z_edges)-1);
    
    % 计算体积分数 
    f_Vol = counts / number_in_cell; 

    %% 更新boxMap
    

    for i = 1:size(counts,1)
        for j = 1:size(counts,2)
            for k = 1:size(counts,3)
                if counts(i,j,k) > 0
                    x_min = x_edges(i);
                    y_min = y_edges(j);
                    z_min = z_edges(k);
                    x_max = x_edges(i+1);
                    y_max = y_edges(j+1);
                    z_max = z_edges(k+1);
                    if x_min>=cube_x_min && y_min>=cube_y_min && z_min>=cube_z_min && x_max<=cube_x_max && y_max<=cube_y_max && z_max<=cube_z_max
                        % 生成唯一标识键
                        key = sprintf('%.6f_%.6f_%.6f_%.6f_%.6f_%.6f',...
                                      x_min, y_min, z_min, x_max, y_max, z_max);
                        
                        % 更新或创建键值对
                        if isKey(boxMap, key)
                            boxMap(key) = boxMap(key) + f_Vol(i,j,k);
                        else
                            boxMap(key) = f_Vol(i,j,k);
                        end
                    end
                end
            end
        end
    end
end

%% 写入所有box到文件
keys = boxMap.keys();
for k_idx = 1:length(keys)
    k_idx
    key = keys{k_idx};
    alpha = boxMap(key);
    
    % 解析坐标参数
    coord = sscanf(key, '%f_%f_%f_%f_%f_%f');
    x_min = coord(1); y_min = coord(2); z_min = coord(3);
    x_max = coord(4); y_max = coord(5); z_max = coord(6);
    
    % 写入boxToCell块
    fprintf(fid, 'boxToCell\n{\n');
    fprintf(fid, '    box (%.6f %.6f %.6f) (%.6f %.6f %.6f);\n',...
            x_min, y_min, z_min, x_max, y_max, z_max);
    fprintf(fid, '    fieldValues\n    (\n');
    fprintf(fid, '        volScalarFieldValue alpha.metal %.6f\n', alpha);
    fprintf(fid, '    );\n}\n\n');
    alpha_total = alpha_total + alpha*(cell_size^3);
end
powder_vol_frac = alpha_total/(cube_y_max^3) %0.6381
%% 收尾格式
fprintf(fid, ');\n');
fclose(fid);
disp(['成功生成文件: ' output_filename]);