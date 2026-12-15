function dirs = genDir(ndir, Euler, STE, dirOpt)
% dirs = genDir(ndir, Euler, STE, dirOpt)
%
% ndir  : number of directions
% Euler : 1 to output Euler angles (ZYX: yaw, pitch, roll), 0 for vectors
% STE   : 1 for spherical tensor encoding (rotations matter), 0 for LTE
% dirOpt: (optional) options for counts without a built-in table
%         (other than 1, 2, 3, 4, 6, 9, 10), and for STE with Euler angles
%         (always optimized on SO3 for ndir > 1).
%   costS2     : method for direction vectors (LTE, or STE without Euler).
%                'builtin' (default): spiral phylotaxis start refined by
%                  electrostatic repulsion (no extra toolbox needed).
%                'ESRS2': GFO toolbox. ('GFOS2' is not offered: it fails in
%                  GFO because util.legendreP is missing from the toolbox.)
%   costSO3    : GFO mode for STE with Euler angles (rotations on SO3).
%                'GFOD2' (default, recommended), 'GFO', 'ESRD2', 'ESR'
%   The GFO toolbox (https://github.com/Neurophysics-CFIN/GFO) must be on
%   the path for STE with Euler angles (ndir > 1), or when costS2 is a GFO
%   mode and ndir has no built-in table.
%   Lmax, s, kappa : GFO hyperparameters. Leave empty for GFO defaults,
%                    or give all three.
%   useLibrary : 0 (default) to always optimize. 1 to load GFO's
%                precomputed set when it exists (only with default
%                hyperparameters). Faster, but library sets can differ
%                slightly from a fresh optimization.

    if nargin < 4
        dirOpt = [];
    end
    dirOpt = setDirOptDefaults(dirOpt);

    % STE with Euler angles: rotations optimized on SO3 with the GFO toolbox
    % (https://github.com/Neurophysics-CFIN/GFO) for any count > 1. The
    % tables below only spread one waveform axis, not full rotations.
    rotSO3 = (STE == 1 && Euler == 1 && ndir > 1);
    if rotSO3
        R = gfoRotations(ndir, 'SO3', dirOpt);
        dirs = RotMatToEulerZYX(permute(R, [3 1 2]));
    else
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
            % Dirs optimized to cover full sphere (S2): built-in electrostatic
            % repulsion by default, or GFO.
            if strcmp(dirOpt.costS2, 'builtin')
                dirs = estaticDirs(ndir);
            else
                R = gfoRotations(ndir, 'S2', dirOpt);
                dirs = reshape(R(:,3,:), 3, []).'; % GFO S2 sets rotate z onto each direction
            end
            % Negate every 2nd vector to cover the full sphere (both methods
            % optimize antipodally symmetric sets). Does not change b-values,
            % but helps FSL eddy separate eddy-current fields (as for 10 dirs).
            dirs(2:2:end,:) = -dirs(2:2:end,:);
        end

    end
    %Normalize if using dirvec
    if ~rotSO3
        dirs = dirs/max(sqrt(sum(dirs.^2,2)));
    end

    % If output is Euler angles, convert dirvec
    if Euler == 1 && ~rotSO3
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

function dirOpt = setDirOptDefaults(dirOpt)
    defaults = struct('costSO3', 'GFOD2', 'costS2', 'builtin', ...
        'Lmax', [], 's', [], 'kappa', [], 'useLibrary', 0);
    for f = fieldnames(defaults)'
        if ~isfield(dirOpt, f{1}) || isempty(dirOpt.(f{1}))
            dirOpt.(f{1}) = defaults.(f{1});
        end
    end
end

function dirs = estaticDirs(ndir)
    % Directions on the sphere: spiral phylotaxis starting guess
    % (https://doi.org/10.1002/mrm.22898) refined by electrostatic repulsion
    % (antipodally symmetric). The first direction is fixed at [0 0 1].
    thetx0 = pi/2*sqrt((0:ndir-1)/ndir);
    phix0 = 0:2.4:2.4*ndir-1.2;
    x0 = [phix0', thetx0'];
    if ndir <= 60
        % Refine initial guess via electrostatic repulsion
        options = optimoptions('fminunc','Display','notify');
        x = fminunc(@(x) estaticCost(x),x0(2:end,:),options);
    else
        % Gains from optimization over spiral phylotaxis are negligible
        % for many directions
        x = x0(2:end,:);
    end
    dirs = toCart([[0,0];x]);
end

function C = estaticCost(phiThet)
    % use spherical coordinates to define directions. Only phi and theta
    % required. We also fix a direction at [0 0] to make convergence more
    % stable.
    phiThet = [[0 0]; phiThet];
    pos = toCart(phiThet);
    pos = [-pos;pos];
    C = 0;
    for n=1:size(pos,1)
        for m=n+1:size(pos,1)
            C = C + 1/sum((pos(n,:) - pos(m,:)).^2);
        end
    end
    C = C/size(pos,1)^2/1000;
end

function pos = toCart(phiThet)
    pos = sin(phiThet(:,2));
    pos = [pos.*cos(phiThet(:,1)),pos.*sin(phiThet(:,1)),cos(phiThet(:,2))];
end

function R = gfoRotations(ndir, space, dirOpt)
    % 3x3xN rotation matrices from the GFO toolbox (space: 'SO3' or 'S2'):
    % precomputed library set when available, otherwise optimized.
    if strcmp(space, 'SO3')
        mode = dirOpt.costSO3;
        valid = {'GFOD2', 'GFO', 'ESRD2', 'ESR'};
        allowed = valid;
    else
        mode = dirOpt.costS2;
        valid = {'ESRS2'}; % GFOS2 fails upstream (util.legendreP missing in GFO)
        allowed = [{'builtin'}, valid];
    end
    if ~ismember(mode, valid)
        error('dirOpt.cost%s must be one of: %s. Got ''%s''.', space, strjoin(allowed, ', '), mode)
    end
    if exist('GFO_generateSet', 'file') ~= 2
        error(['%d directions with dirOpt.cost%s = ''%s'' needs the GFO toolbox on the path.\n' ...
               'Get it from https://github.com/Neurophysics-CFIN/GFO and addpath its root folder.'], ndir, space, mode)
    end
    hyper = {dirOpt.Lmax, dirOpt.s, dirOpt.kappa};
    nGiven = sum(~cellfun(@isempty, hyper));
    if nGiven == 0
        libFile = fullfile(fileparts(which('library.loadSet')), sprintf('%s_%04d', mode, ndir));
        if dirOpt.useLibrary && exist(libFile, 'file')
            fprintf('  INFO: loading %d-direction %s set from GFO library\n', ndir, mode)
            R = library.loadSet(ndir, mode);
        else
            fprintf('  INFO: optimizing %d-direction %s set with GFO\n', ndir, mode)
            R = GFO_generateSet(ndir, mode);
        end
    elseif nGiven == 3
        fprintf('  INFO: optimizing %d-direction %s set with GFO (Lmax=%g, s=%g, kappa=%g)\n', ndir, mode, hyper{:})
        R = GFO_generateSet(ndir, mode, hyper{:});
    else
        error('dirOpt: give all of Lmax, s and kappa, or none (GFO defaults)')
    end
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