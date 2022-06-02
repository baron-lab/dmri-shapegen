function dirs = genDirOGSE(Navepgse, Naveogse, Nb0, freq, filename, ndir, platform)

    if nargin<7
        % 0: siemens
        % 1: bruker
        platform = 0;
    end
    if nargin<6 || isempty(ndir)
        ndir = 4;
    end
    if nargin<5 || isempty(filename)
        filename = 'dirs_OGSE';
    end

    % Check for incompatibilities
    if (platform == 1) && Navepgse>0 && Naveogse>0
        warning('For bruker, can not specify different numbers of directions for pgse and ogse. Using case with max averages.')        
        Navepgse = max([Navepgse, Naveogse]);
        Naveogse = 0;
    end

    Nogse = ndir*Naveogse;
    Npgse = ndir*Navepgse;
    Ntotal = Npgse + Nogse + Nb0;

    dirs0 = gendirs(ndir);
    dirs = zeros(Ntotal,5);
    isFilled = false(Ntotal,1);

    % Fill ogse. Use alternating sign to get pos and neg eddy currents (more robust correction when you have both)
    % These are distributed evenly for gradient duty cycle reduction (this is the most demanding case)
    dn = Ntotal/Nogse;
    val = 1.0;
    for n=1:Nogse
        m = round(1+dn*(n-1));
        n_dir = mod(n,ndir)+1;
        dirs(m,:) = [val*dirs0(n_dir,:) 0 freq];
        isFilled(m) = true;
        if n_dir == 1
            % after every loop through directions, switch to negative direction
            val = -val;
        end
    end

    % Fill b0
    dn = Ntotal/Nb0;
    for n=1:Nb0
        m0 = round(1+dn*(n-1));
        m=m0;
        mshift = 1;
        while (m>Ntotal) || (m<1) || isFilled(m)
            if (m+mshift > 0) && (m+mshift <= Ntotal)
                m=m0+mshift;
            end
            if mshift>0
                mshift = mshift+1;
            end
            mshift = -mshift;
            if abs(mshift)>200
                error('cannot fill b0')
            end
        end
        dirs(m,:) = [0 0 0 2 0];
        isFilled(m) = true;
    end

    % Fill rest with pgse
    val = 1.0;
    n=1;
    for m=1:Ntotal
        if ~isFilled(m)
            n_dir = mod(n,ndir)+1;
            dirs(m,:) = [val*dirs0(n_dir,:) 2 0];
            isFilled(m) = true;
            if n_dir == 1
                % after every loop through directions, switch to negative direction
                val = -val;
            end
            n=n+1;
        end
    end
    
    % Write out file
    switch platform
    case 0
        if length(filename)<4 || ~strcmp(filename(end-3:end), '.dvs')
            filename = [filename, '.dvs'];
        end
        fid = fopen( filename, 'wt' );
        fprintf( fid, '#Gradient scheme for diffusion dispersion (i.e., OGSE): ndir = %d, Navepgse=%d, Naveogse=%d, Nb0=%d, freq=%d\n\n\n',...
            ndir, Navepgse, Naveogse, Nb0, freq);
        fprintf( fid, '[directions=%d]\n\n\n', Ntotal );
        fprintf( fid, 'coordinatesystem = xyz\n\n' );
        fprintf( fid, 'normalisation = none\n\n\n' );
        for n=1:size(dirs,1)
            fprintf( fid, 'Vector[%d]=(%.5f,%.5f,%.5f,%d,%d)\n', n-1, dirs(n,1), dirs(n,2), dirs(n,3), dirs(n,4), dirs(n,5) );
        end
        fclose(fid);
    case 1
        if length(filename)>3 && strcmp(filename(end-3:end), '.dat')
            filename = filename(1:end-4);
        end
        filename = sprintf('%s_Ndir%d_Nave%d_Nb0%d.dat', filename, ndir, Navepgse, Nb0);
        fid = fopen( filename, 'wt' );
        fprintf(fid, '[directions=%d]\n', Ntotal);
        fprintf(fid, 'CoordinateSystem = xyz\n');
        fprintf(fid, 'Normalisation = unity\n');
        for n=1:size(dirs,1)
            fprintf( fid, ['Vector[%d] = ( %.5f, %.5f, %.5f )\n'], n-1, dirs(n,1), dirs(n,2), dirs(n,3) );
        end
        fclose(fid);
    otherwise
        error('unknown platform')
    end
    
end

function dirs = gendirs(ndir)
    % NB: all directions schemes are normalized due to b-value scaling assumptions.
    switch ndir
    case 4
        % tetrahedral
        dirs = [1, 1, 1;
        -1, 1, 1;
        1, -1, 1;
        1, 1, -1];
    case 6
        % % optimal 6 dir for generating high b
        % dirs = [1, 1, 0;
        % 1, -1, 0;
        % 1, 0, 1;
        % 1, 0, -1;
        % 0, 1, 1;
        % 0, 1, -1];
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
        dirs = dirs/max(abs(dirs(:)));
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
    otherwise
        error('unknown number of directions')
    end
end