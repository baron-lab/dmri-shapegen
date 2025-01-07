function dirs = genDir(ndir)
    % All directions are normalized to 1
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
        % Starting guess is spiral phylotaxis. See https://doi.org/10.1002/mrm.22898
        thetx0 = pi/2*sqrt((0:ndir-1)/ndir); 
        phix0 = 0:2.4:2.4*ndir-1.2;
        x0 = [phix0', thetx0'];
        C0 = estaticCost(x0(2:end,:));
        %figure; dirsPlot = toCart(x0); plot3(dirsPlot(:,1),dirsPlot(:,2),dirsPlot(:,3),'.');
        %figure; dirsPlot = toCart(x0); dirsPlot = [dirsPlot; -dirsPlot]; plot3(dirsPlot(:,1),dirsPlot(:,2),dirsPlot(:,3),'.');
        if ndir <= 60
            % Refine initial guess via electrostatic repulsion
            options = optimoptions('fminunc','Display','notify');
            x = fminunc(@(x) estaticCost(x),x0(2:end,:),options);
            Cout = estaticCost(x(2:end,:));
        else
            % Gains from optimization over spiral phylotaxis are negligible
            % for many directions
            x = x0;
        end
        dirs = toCart([[0,0];x]);
        figure; dirsPlot = [-dirs;dirs]; plot3(dirsPlot(:,1),dirsPlot(:,2),dirsPlot(:,3),'.');
    end
    dirs = dirs/max(sqrt(sum(dirs.^2,2)));

    % dirsPlot = [-dirs;dirs];
    % figure; plot3(dirsPlot(:,1),dirsPlot(:,2),dirsPlot(:,3),'.')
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


