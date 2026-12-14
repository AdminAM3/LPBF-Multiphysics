% 读取数据文件（假设文件名为particles.txt）
data = readtable('LongPowderBed.csv'); % 如果报错，请检查列名或使用'Delimiter'参数
% 提取数据列：radius, x, y, z
radius = data.radius;     % 第3列：半径
x = data.("Points_0");   % 第4列：X坐标（列名可能自动转换为Points_0）
y = data.("Points_1");   % 第5列：Y坐标
z = data.("Points_2");   % 第6列：Z坐标

% ========== 方法1：3D球体精确渲染（适合少量数据） ==========
% 生成球体模板
[sphereX, sphereY, sphereZ] = sphere(20); % 20为球面细分精度

% 创建颜色映射
colorMap = jet(256); % 使用jet色图
minRadius = min(radius);
maxRadius = max(radius);
colorIndex = round((radius - minRadius)/(maxRadius - minRadius) * 255) + 1;
colorIndex(colorIndex < 1) = 1;
colorIndex(colorIndex > 256) = 256;

% 可视化
figure;
hold on;
for i = 1:length(radius)
    % 缩放和平移球体
    scaledX = sphereX * radius(i) + x(i);
    scaledY = sphereY * radius(i) + y(i);
    scaledZ = sphereZ * radius(i) + z(i);
    
    % 绘制球体并着色
    surf(scaledX, scaledY, scaledZ,...
        'FaceColor', colorMap(colorIndex(i), :),...
        'EdgeColor', 'none');
end

% 图形美化
axis equal;
xlabel('X'); ylabel('Y'); zlabel('Z');
title('颗粒三维分布（真实比例）');
colormap(colorMap);
colorbar('Ticks', linspace(0,1,5),...
         'TickLabels', linspace(minRadius, maxRadius, 5));
view(3); grid on;
light; lighting gouraud; % 添加光照
hold off;


%% 计算重叠
overlap_d = [];
overlap_ratio = [];
for i = 1:(length(x)-1)
    for j = (i+1):length(x)
        distance_center = sqrt((x(i)-x(j))^2 + (y(i)-y(j))^2 + (z(i)-z(j))^2);
        if 0.9 * (radius(i)+radius(j)) < distance_center && distance_center < 1.02* (radius(i)+radius(j))
            overlap_d = [overlap_d, distance_center - radius(i) - radius(j)];
            overlap_ratio = [overlap_ratio, (distance_center - radius(i) - radius(j))/distance_center];
        end
    end
end
% mean -0.0213  -6.8680e-04

%% 
% idx = (y-radius) > 250 | (radius > 15 & y >245);
idx = (y-radius) > 210 | (radius >= 15 & y >220);
x_box = x(idx);
y_box = y(idx);
z_box = z(idx);
radius_box = radius(idx);

% 创建颜色映射
colorMap = jet(256); % 使用jet色图
minRadius = min(radius_box);
maxRadius = max(radius_box);
colorIndex = round((radius_box - minRadius)/(maxRadius - minRadius) * 255) + 1;
colorIndex(colorIndex < 1) = 1;
colorIndex(colorIndex > 256) = 256;

% 可视化
figure;
hold on;
for i = 1:length(radius_box)
    % 缩放和平移球体
    scaledX = sphereX * radius_box(i) + x_box(i);
    scaledY = sphereY * radius_box(i) + y_box(i);
    scaledZ = sphereZ * radius_box(i) + z_box(i);

    % 绘制球体并着色
    surf(scaledX, scaledY, scaledZ,...
        'FaceColor', colorMap(colorIndex(i), :),...
        'EdgeColor', 'none');
end

% 图形美化
axis equal;
xlabel('X'); ylabel('Y'); zlabel('Z');
title('颗粒三维分布（选区）');
colormap(colorMap);
% colorbar('Ticks', linspace(0,1,5),...
%          'TickLabels', linspace(minRadius, maxRadius, 5));
colorbar
view(3); grid on;
light; lighting gouraud; % 添加光照
hold off;

%%
x = x_box;
y = y_box;
z = z_box;
radius = radius_box;

%% 调整xyz

x = x - 150;
x = x/1000000;
y = y-100;
y = y/1000000;
z = z - 150;
z = z/1000000;
radius = radius/1000000;

% x = x - 100;
% x = x/1000000;
% y = y-440;
% y = y/1000000;
% z = z - 100;
% z = z/1000000;
% radius = radius/1000000;

%% 输出文件部分保持不变
outputFileName = 'FieldsDataPowderBede90_0526.txt';
fid = fopen(outputFileName, 'w');

if fid == -1
    error('Cannot open file for writing: %s', outputFileName);
end

for i = 1:length(x)
    fprintf(fid, 'sphereToCell\n');
    fprintf(fid, '{\n');
    fprintf(fid, '    centre (%.8f %.8f %.8f);\n', x(i), y(i), z(i));
    fprintf(fid, '    radius %.8f;\n', radius(i));
    fprintf(fid, '    fieldValues\n');
    fprintf(fid, '    (\n');
    fprintf(fid, '        volScalarFieldValue alpha.metal 1\n');
    fprintf(fid, '    );\n');
    fprintf(fid, '}\n\n');
end

fclose(fid);
disp(['Data written to ', outputFileName]);