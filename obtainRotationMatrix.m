function R = obtainRotationMatrix(yaw, pitch, roll)
    % Define rotation matrices
    Rz_yaw = [cos(yaw) -sin(yaw) 0; sin(yaw) cos(yaw) 0; 0 0 1];
    Ry_pitch = [cos(pitch) 0 sin(pitch); 0 1 0; -sin(pitch) 0 cos(pitch)];
    Rx_roll = [1 0 0; 0 cos(roll) -sin(roll); 0 sin(roll) cos(roll)];

    % Combine rotations
    R = Rz_yaw * Ry_pitch * Rx_roll;
end