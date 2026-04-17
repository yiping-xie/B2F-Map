function yaw = extractYaw(T)
    % Extract the rotation matrix from the 4D transformation matrix
    R = T(1:3, 1:3);
    
    % Calculate the yaw angle from the rotation matrix elements
    yaw = atan2(R(2,1), R(1,1));
end
