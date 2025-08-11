clear;
frequency=28e9;
c=3e8;
num_x=64;
num_z=64;
grid_num=400;

%% system setting
lambda=c/frequency;
spacing=lambda/2;
aperture_x=spacing*(num_x-1);
aperture_z=spacing*(num_z-1);

%% Y axis distance
y_distance=aperture_x*2.5;

%% Virtual point
coor_virtual=aperture_x*[-2.5/3,-2.5,-2.5/2];
%% Antenna array
coor_antenna=zeros(num_x*num_z,3);
for x=1:num_x
    for z=1:num_z
        count=num_z*(x-1)+z;
        coor_antenna(count,1)=spacing*(x-(num_x+1)/2);
        coor_antenna(count,3)=spacing*(z-(num_z+1)/2);
    end
end
diver_distance=sqrt(sum((coor_virtual-coor_antenna).^2,2));
diver_codeword=exp(-1j*2*pi*diver_distance/lambda);

%% NF meshgrid

x_list=linspace(-y_distance-aperture_x/2,y_distance+aperture_x/2,grid_num);
z_list=linspace(-y_distance-aperture_z/2,y_distance+aperture_z/2,grid_num);
[x_grid,z_grid]=meshgrid(x_list,z_list);
x_vec=reshape(x_grid,[1,length(x_list)*length(z_list)]);
z_vec=reshape(z_grid,[1,length(x_list)*length(z_list)]);
power_vec=zeros(1,length(x_list)*length(z_list));

for i=1:length(power_vec)
    x=x_vec(i);
    z=z_vec(i);
    coor_user=[x,y_distance,z];
    user_distance=sqrt(sum((coor_user-coor_antenna).^2,2));
    channel=exp(-1j*2*pi*user_distance'/lambda);
    power_vec(i)=abs(channel*diver_codeword);
end
power_grid=reshape(power_vec,size(x_grid))/num_x/num_z;

figure
hold on
imagesc(x_list,z_list,power_grid);
colormap jet;
colorbar;

% f = figure('Color','none', 'Units','pixels', 'Position',[100 100 1000 1000]);
% imagesc(x_list,z_list,power_grid);
% colormap jet;
% axis off;
% axis image;  % 保持像素长宽比为1:1
% set(gca, 'Position', [0 0 1 1]);  % 图像铺满整张 figure
% exportgraphics(f, 'npj1.png', ...
%     'ContentType','image', ...
%     'BackgroundColor','none', ...  % 改为 'white' 如果不想透明
%     'Resolution', 300);
% axis equal