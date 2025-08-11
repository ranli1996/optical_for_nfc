clear;
c=3e8;
central_frequency=28e9;
num_x=64;
num_z=64;
grid_num=400;
frequency_list=linspace(0.95,1.05,7)*central_frequency;

%% system setting
central_lambda=c/central_frequency;
spacing=central_lambda/2;
aperture_x=spacing*(num_x-1);
aperture_z=spacing*(num_z-1);
lambda_list=c./frequency_list;

%% Y plane
y_plane_distance=aperture_x*10;


%% Antenna array
coor_antenna=zeros(num_x,3);
for x=1:num_x
    coor_antenna(x,1)=spacing*(x-(num_x+1)/2);
end

%% Time delay module
sin_theta_upper=sqrt(2)/16*6;
sin_theta_lower=sqrt(2)/16*4;
sin_theta_central=sqrt(2)/16*5;
frequency_high=frequency_list(end);
frequency_low=frequency_list(1);
bandwidth=frequency_high-frequency_low;

p_value=ceil(max([frequency_low*(sin_theta_upper-sin_theta_central),frequency_high*(sin_theta_central-sin_theta_lower)])/bandwidth);
sin_theta_prime=sin_theta_central-2*p_value;

alpha_value=1/2/(aperture_x*15);

fake_distance=-coor_antenna(:,1)*sin_theta_prime+coor_antenna(:,1).^2*alpha_value;

%% simulation
power_grids=zeros(grid_num,grid_num,7);
for index=1:7
    new_lambda=lambda_list(index);
    rain_codeword=exp(-1j*2*pi*fake_distance/new_lambda);
    
    %% NF meshgrid
    x_list=linspace(-y_plane_distance-aperture_x/2,y_plane_distance+aperture_x/2,grid_num);
    z_list=linspace(-y_plane_distance-aperture_z/2,y_plane_distance+aperture_z/2,grid_num);
    [x_grid,z_grid]=meshgrid(x_list,z_list);
    x_vec=reshape(x_grid,[1,length(x_list)*length(z_list)]);
    z_vec=reshape(z_grid,[1,length(x_list)*length(z_list)]);
    power_vec=zeros(size(x_vec));
    for i=1:length(power_vec)
        x=x_vec(i);
        z=z_vec(i);
        coor_user=[x,y_plane_distance,z];
        user_distance=sqrt(sum((coor_user-coor_antenna).^2,2));
        channel=exp(-1j*2*pi*user_distance'/new_lambda);
        power_vec(i)=abs(channel*rain_codeword);
    end
    power_grids(:,:,index)=reshape(power_vec,size(x_grid))/num_x;
    % figure
    % hold on
    % imagesc(x_list,z_list,power_grids(:,:,index));
    % colormap jet;
    % colorbar;
    % axis equal
    % axis([x_list(1),x_list(end),z_list(1),z_list(end)]);
    % xticks([]);
    % yticks([]);
%%%%%%%%%%%%%%%%%
    % x_list=linspace(-aperture_x*20,aperture_x*20,grid_num);
    % y_list=linspace(0,aperture_x*40,grid_num);
    % [x_grid,y_grid]=meshgrid(x_list,y_list);
    % x_vec=reshape(x_grid,[1,length(x_list)*length(y_list)]);
    % y_vec=reshape(y_grid,[1,length(x_list)*length(y_list)]);
    % power_vec=zeros(size(x_vec));
    % for i=1:length(power_vec)
    %     x=x_vec(i);
    %     y=y_vec(i);
    %     coor_user=[x,y,0];
    %     user_distance=sqrt(sum((coor_user-coor_antenna).^2,2));
    %     channel=exp(-1j*2*pi*user_distance'/new_lambda);
    %     power_vec(i)=abs(channel*rain_codeword);
    % end
    % power_grids(:,:,index)=reshape(power_vec,size(x_grid))/num_x;
    % figure
    % hold on
    % imagesc(x_list,y_list,power_grids(:,:,index));
    % colormap jet;
    % colorbar;
    % axis equal
    % axis([x_list(1),x_list(end),y_list(1),y_list(end)]);
    % xticks([]);
    % yticks([]);
end
for i=1:7
    temp_data=power_grids(:,:,i);
    power_grids(:,:,i)=temp_data/max(temp_data(:));
end

rainbow=[
    255, 0, 0;
    255, 127, 0;
    255, 255, 0;
    0, 255, 0;
    0, 0, 255;
    75, 0, 130;
    148, 48, 211]/255;

r_value=zeros(size(temp_data));
g_value=zeros(size(temp_data));
b_value=zeros(size(temp_data));
for i=7:(-1):1
    r_value=r_value+power_grids(:,:,i)*rainbow(i,1);
    g_value=g_value+power_grids(:,:,i)*rainbow(i,2);
    b_value=b_value+power_grids(:,:,i)*rainbow(i,3);
end
r_value=r_value/max(r_value(:));
g_value=g_value/max(g_value(:));
b_value=b_value/max(b_value(:));
rgb_image = cat(3, r_value, g_value, b_value);

imshow(rgb_image)