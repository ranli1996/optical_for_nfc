close all; clear all; path(pathdef); clc;
disp(datestr(now));
addpath(genpath(pwd))

%% sys para
R=20; % distance
Nty=129; % antenna number
% R=10; 
% Nty=65;

Ntz=Nty;Nry=Nty;Nrz=Nry; % antenna number
c = 3e8;
fc = 30e9; % frequency

lambda = c/fc;% wavelength
dt=lambda/2;dr=lambda/2;d=dt; % antenna spacing (half-wavelength)

Aty=(Nty-1)*dt;% aperature
Ary=(Nry-1)*dr;
%% geometric para: Rx location (R,theta,phi)
phi=pi/2;
theta=0;

ref_path=lambda/(4*pi);
beta2=(ref_path/R)^2; % path loss

%% orthogonal communication mode 
% Orth: bright spots
% P: correspoing beamfocusing vectors that concentrated energy at a bright spot
[Orth,P] = generate_orth_mode_UPA(Nty,Ntz, Nry,Nrz, dt,dr,R,theta,lambda);
% channel
Hr = generate_NF_LOS_UPA(Nty,Ntz,Nry,Nrz,dt,dr,R,theta,phi,lambda,ref_path);
H=Hr/sqrt(beta2); % normalized channel 

%% beamspace channel
HP = H * P; % Size: (Nry*Nrz) × Nmodes
% Reshape HP into 3D (Y × Z × Nmodes)
HP_3D = reshape(HP, [Nry, Nrz, size(P, 2)]);
[nty_mat, ntz_mat] = meshgrid(-(Nty-1)/2:(Nty-1)/2, -(Ntz-1)/2:(Ntz-1)/2);
y_axis = -(Nty-1)/2 : (Nty-1)/2;  % Y-axis positions
z_axis = -(Ntz-1)/2 : (Ntz-1)/2;  % Z-axis positions
Nmode=size(P, 2); % number of orth bright spots


%% Plot normalized Fresnel diffraction pattern for each bright spot
figure;
for m = 1:Nmode
    % Y-Z amplitude distribution for mode m
    subplot(ceil(sqrt(Nmode)), ceil(sqrt(Nmode)), m);
    mode_pattern = abs(HP_3D(:, :, m));
    normalized_pattern = mode_pattern / max(mode_pattern(:)); % Normalize to [0,1]
    imagesc(z_axis, y_axis, normalized_pattern);  % Specify x=z_axis, y=y_axis
    hold on;
    colorbar;
    xlabel('$n_{\rm r}^{\rm z}$','FontSize', 14, 'Fontname', 'Times', 'Interpreter', 'latex');
    ylabel('$n_{\rm r}^{\rm y}$','FontSize', 14, 'Fontname', 'Times', 'Interpreter', 'latex');
    axis square tight; 
end

