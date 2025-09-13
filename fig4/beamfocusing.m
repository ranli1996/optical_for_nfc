function p = beamfocusing(Nty,Ntz,dt,dr,R,theta,phi,lambda,nry,nrz)
% Nty,Ntz: number of antennas at Tx UPA
% dt: Tx antenna spacing
% dr: Rx antenna spacing
% lambda: wavelength
% (0,0,0): Tx location
% (R,theta,phi): Rx location
% (nry,nrz):  focal point at Rx UPA

%% analog beamfocusing
[nty_mat, ntz_mat] = meshgrid(-(Nty-1)/2:(Nty-1)/2, -(Ntz-1)/2:(Ntz-1)/2);
tx_y = nty_mat(:) * dt;
tx_z = ntz_mat(:) * dt;
tx_pos = [zeros(numel(tx_y), 1), tx_y, tx_z]; % [0, y, z] positions

rx_pos = [R*cos(theta)*sin(phi), ...
          R*sin(theta)*sin(phi) + nry*dr, ...
          R*cos(phi) + nrz*dr];

distances = sqrt(sum((tx_pos - rx_pos).^2, 2));
p = exp(2j*pi*(distances - R)/lambda);
% p = reshape(p, Nty, Ntz); % Reshape if needed (Nty×Ntz)
