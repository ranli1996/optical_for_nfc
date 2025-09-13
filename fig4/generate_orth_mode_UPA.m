function [OrthYZ,Pyz_unit] = generate_orth_mode_UPA(Nty,Ntz, Nry,Nrz, dt,dr,R,theta,lambda)
% reference: L. Chen, X. Yuan and Y. -J. A. Zhang, "Quasi-Orthogonal Beamforming in Near-Field Line-of-Sight MIMO Channel," in IEEE Transactions on Wireless Communications

% Nty,Ntz: number of antennas at Tx UPA
% Nry,Nrz: number of antennas at Rx UPA
% dt: Tx antenna spacing
% dr: Rx antenna spacing
% lambda: wavelength
% (0,0,0): Tx location
% (R,theta,phi): Rx location
% (nry,nrz): focal point at Rx UPA
phi=pi/2;
% beam resolution: Dy_ceil, Dz_ceil
DeltaY=@(r) ceil(lambda*r/(dt*dr*(1-sin(theta)^2)*Nty));
DeltaZ=@(r) ceil(lambda*r/(dt*dr*Ntz));
Dy_ceil=DeltaY(R); 
Dz_ceil=DeltaZ(R);
Nry_bar=floor(Nry/2);
Nrz_bar=floor(Nrz/2);
% EDoF: number of orth modes
NedofY=@(r) floor(1+floor( 2*Nry_bar/DeltaY(r)));
NedofZ=@(r) floor(1+floor( 2*Nrz_bar/DeltaZ(r)));

%% Orth Modes
OrthY0=zeros(1,NedofY(R)); 
OrthZ0=zeros(1,NedofZ(R)); 
% Neff=NedofY(R)*NedofZ(R);
%%% Y direction
OrthY0(1)=ceil(mod(Nry-1,Dy_ceil)/2); % sample evenly 
for id=2:NedofY(R)
    OrthY0(id)=OrthY0(id-1)+Dy_ceil; % from the lowest to the highest
end
OrthY=OrthY0(OrthY0<=Nry-1)-(Nry-1)/2;
%%% Z direction
OrthZ0(1)=ceil(mod(Nrz-1,Dz_ceil)/2);
for id=2:NedofZ(R)
    OrthZ0(id)=OrthZ0(id-1)+Dz_ceil; % from the lowest to the highest
end
OrthZ=OrthZ0(OrthZ0<=Nrz-1)-(Nrz-1)/2;

%% Y&Z
[OY, OZ] = meshgrid(OrthY, OrthZ);
% Reshape into a list of (y,z) pairs
coordinates = [OY(:), OZ(:)];
dist=sqrt(coordinates(:,1).^2 + coordinates(:,2).^2);
[~, sort_idx] = sort(dist);
OrthYZ = coordinates(sort_idx, :);
Nmode=size(OrthYZ,1);
Pyz = zeros(Nty * Ntz, Nmode);
for nn=1:Nmode % -(Nr-1)/2:(Nr-1)/2
    nry=OrthYZ(nn,1);nrz=OrthYZ(nn,2);
    Pyz(:,nn)=beamfocusing(Nty,Ntz,dt,dr,R,theta,phi,lambda,nry,nrz);
end
Pyz_unit=Pyz; % each element has unit modulus
