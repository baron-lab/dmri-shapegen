function dirs = genDir(ndir, Euler, STE)
    switch ndir
    case 10
        % optimal 6 dir for generating high b, plus scaled tetrahedral
        % some are made negative to distribute the directions more evenly
        % accross a sphere, which is supposed to help for FSL EDDY
        dirs = [-sqrt(2/3)*[1 1 1];
        [1, 1, 0];
        -sqrt(2/3)*[1 1 -1];
        -[1, -1, 0];
        [1, 0, 1];
        sqrt(2/3)*[1 -1 1];
        -[0, 1, 1];
        sqrt(2/3)*[-1 1 1];
        [1, 0, -1];
        [0, 1, -1]];
    case 9
        % see  https://doi.org/10.1002/mrm.26055
        c1 = 1/sqrt(2);
        dirs = [1, 0, 0;
        0, c1, c1;
        0, c1, -c1;
        0, 1, 0;
        c1, 0, c1;
        c1, 0 , -c1;
        0, 0, 1;
        c1, c1, 0;
        c1, -c1, 0];
    case 6
        % icosahedral. see  https://doi.org/10.1002/mrm.27959
        % See also: ISMRM 2022 abstract 0514. Can be used for rapid ufa with actual MK computation
        c1 = sqrt((5-sqrt(5))/10);
        c2 = sqrt((5+sqrt(5))/10);
        dirs = [0, c1, c2;
        0, c1, -c2;
        c1, c2, 0;
        c1, -c2, 0;
        c2, 0, c1;
        -c2, 0 , c1];
    case 4
        % tetrahedral
        dirs = [1, 1, 1;
        -1, 1, 1;
        1, -1, 1;
        1, 1, -1];
        dirs = dirs/sqrt(3);
    case 3
        % orthogonal. Distribute gradients to reduce heating
        dirs = [1, 1, -0.5;
        -0.5, 1, 1;
        1, -0.5, 1];
        dirs = dirs/1.5; % normalize
    case 2
        % should only be done if b=0
        dirs = [1 0 0;
            -1 0 0];
    case 1
        % should only be done if b=0
        dirs = [1, 1, 1]/sqrt(3); %  Chosen to be compatible with efficient direction schemes
    otherwise
        % For LTE (and STE wout Euler), dirs optimized to cover full
        % sphere (SO2)
        % For STE with Euler, dirs optimized based on SO3  
        % Both optimizations from https://doi.org/10.1002/mrm.70489
        if STE == 1 && Euler == 1
            [t, x, y, z]  = isotropic_SO3(ndir, 'electro');
            dirs = QuatToEulerZYX(t, x, y, z);
        else
            [dirs,~] = isotropic_S2(ndir,'electro',[],[],[]);
            dirs(2:2:end,:) = -dirs(2:2:end,:); % Negate odd vecs to cover full sphere
        end
    end

    %Normalize if using dirvec
    if STE ~= 1 || Euler ~= 1
        dirs = dirs/max(sqrt(sum(dirs.^2,2)));
    end

    % If output is Euler angles, convert dirvec
    if Euler == 1 && [STE == 0 || length(dirs) < 11]
        R_dirvec = DirVecs2RotMats(dirs);
        dirs = RotMatToEulerZYX(R_dirvec);
    end

    % Plot rotations for QA
    E = eye(3);
    v  = zeros(ndir,3,3);

    if ndir > 9
        if Euler == 1
            for i=1:ndir
                R = Eul2RotMat(dirs(i,1), dirs(i,2), dirs(i,3));
                v(i,:,:) = R * E;
            end
        else
            v = DirVecs2RotMats(dirs);
        end
        plotAndAnalyze(squeeze(v),STE);
    end
end

function eul = QuatToEulerZYX(t,x,y,z)
    % Ensure inputs are column vectors
    t = t(:); x = x(:); y = y(:); z = z(:);
    % Compute Euler angles
    yaw   = atan2(2*(t.*z + x.*y), 1 - 2*(y.^2 + z.^2)); % Z axis
    pitch = asin(2*(t.*y - z.*x));                     % Y axis
    roll  = atan2(2*(t.*x + y.*z), 1 - 2*(x.^2 + y.^2)); % X axis
    eul = [yaw, pitch, roll];  % In radians
end

function R_all = DirVecs2RotMats(D)
% D: N x 3 matrix of direction vectors
% R_all: N x 3 x 3 rotation matrices

    N = size(D,1);
    R_all = zeros(N,3,3);

    z = [1;0;0];

    for i = 1:N
        d = D(i,:).';
        d = d / norm(d);
        % Rodrigues rotation from z → d
        v = cross(z, d);
        s = norm(v);
        c = dot(z, d);
        vx = [   0   -v(3)  v(2);
               v(3)   0   -v(1);
              -v(2)  v(1)   0   ];
        if s == 0
            % d is parallel or anti-parallel to z
            if c > 0
                R = eye(3);               % no rotation needed
            else
                R = diag([1 -1 -1]);      % 180° rotation around x-axis
            end
        else
            R = eye(3) + vx + vx*vx*((1 - c)/(s^2));
        end
        R_all(i,:,:) = R;
    end
end

function Angles = RotMatToEulerZYX(R_all)
% R_all: N x 3 x 3 rotation matrices
% yaw, pitch, roll: N x 1 vectors (ZYX convention)
%
% R = Rz(yaw) * Ry(pitch) * Rx(roll)
    N = size(R_all,1);
    yaw   = zeros(N,1);
    pitch = zeros(N,1);
    roll  = zeros(N,1);
    for i = 1:N
        R = squeeze(R_all(i,:,:));

        % Optional normalization to reduce drift
        R = R ./ norm(R(1,:));

        % ZYX extraction
        pitch(i) = atan2(-R(3,1), sqrt(R(1,1)^2 + R(2,1)^2));
        yaw(i)   = atan2(R(2,1),  R(1,1));
        roll(i)  = atan2(R(3,2),  R(3,3));

        Angles = [yaw,pitch,roll];
    end
end

function R = Eul2RotMat(yaw,pitch,roll)
    cy=cos(yaw); sy=sin(yaw);
    cp=cos(pitch); sp=sin(pitch);
    cr=cos(roll); sr=sin(roll);
    R = [cy*cp, cy*sp*sr - sy*cr, cy*sp*cr + sy*sr;
         sy*cp, sy*sp*sr + cy*cr, sy*sp*cr - cy*sr;
         -sp,   cp*sr,            cp*cr];
end

function plotAndAnalyze(V, STE)
    % V is N×3×3: rotated basis vectors
    colors = {'r','g','b'}; labels = {};
    figure; hold on; axis equal; grid on;
    xlabel('X'); ylabel('Y'); zlabel('Z');
    view(3); axis([-1 1 -1 1 -1 1]);
    h = [];

    if STE
        kRange = 1:3;
    else
        kRange = 1;
    end

    for k = kRange
        h(end+1) = scatter3(V(:,1,k), V(:,2,k), V(:,3,k), 36, colors{k}, 'filled');
        eigVk = eig(cov(squeeze(V(:,:,k))));
        labels{end+1} = sprintf('%c eig: [%.2f %.2f %.2f]','X'+(k-1),eigVk(1), eigVk(2), eigVk(3));
    end
    legend(h, labels, 'Location', 'best');
end