function H_pathloss = generate_NF_LOS_UPA(Nty, Ntz, Nry, Nrz, dt, dr, R, theta, phi, lambda, ref_path)
% Vectorized near-field LOS UPA channel generator    

% Nty,Ntz: number of antennas at Tx UPA
% Nry,Nrz: number of antennas at Rx UPA
% dt: Tx antenna spacing
% dr: Rx antenna spacing
% lambda: wavelength
% (0,0,0): Tx location
% (R,theta,phi): Rx location
% ref_path: reference path loss

    % Validate odd array dimensions
    if mod(Nty,2)==0 || mod(Ntz,2)==0 || mod(Nry,2)==0 || mod(Nrz,2)==0
        error('Array dimensions should be odd for symmetric indexing');
    end

    % Generate Tx positions (vectorized)
    [nty, ntz] = meshgrid(-(Nty-1)/2:(Nty-1)/2, -(Ntz-1)/2:(Ntz-1)/2);
    Tx_y = nty(:) * dt;
    Tx_z = ntz(:) * dt;
    Tx_pos = [zeros(numel(Tx_y),1), Tx_y, Tx_z]; % [0, y, z] (Nty*Ntz × 3)

    % Generate Rx positions (vectorized)
    [nry, nrz] = meshgrid(-(Nry-1)/2:(Nry-1)/2, -(Nrz-1)/2:(Nrz-1)/2);
    Rx_x = R*cos(theta)*sin(phi) * ones(numel(nry),1);
    Rx_y = R*sin(theta)*sin(phi) + nry(:)*dr;
    Rx_z = R*cos(phi) + nrz(:)*dr;
    Rx_pos = [Rx_x, Rx_y, Rx_z]; % (Nry*Nrz × 3)

    % Compute all pairwise distances (vectorized)
    delta_pos = permute(Rx_pos, [1 3 2]) - permute(Tx_pos, [3 1 2]); % Nr × Nt × 3
    distances = sqrt(sum(delta_pos.^2, 3)); % Nr × Nt

    % Compute channel matrices (vectorized)
    phase_terms = exp(-2j*pi*distances/lambda);
    H_pathloss = (ref_path ./ distances) .* phase_terms;

    % Reshape to match original output dimensions
    H_pathloss = reshape(H_pathloss, [Nry*Nrz, Nty*Ntz]);
end