function genDirOGSE_Siemens(Navepgse, Naveogse, Nb0, freq, filename)
    % tetrahedral scheme assumed

    if nargin<5
        filename = 'dirs_OGSE.dvs';
    end

    ndir = 4;
    Nogse = ndir*Naveogse;
    Npgse = ndir*Navepgse;
    Ntotal = Npgse + Nogse + Nb0;

    dirs0 = gendirs(ndir);
    dirs = cell(Ntotal,1);

    % Fill ogse. Use alternating sign to get pos and neg eddy currents (more robust correction when you have both)
    % These are distributed evenly for gradient duty cycle reduction (this is the most demanding case)
    dn = Ntotal/Nogse;
    val = 1.0;
    for n=1:Nogse
        m = round(1+dn*(n-1));
        n_dir = mod(n,ndir)+1;
        dirs{m} = sprintf('Vector[%d]=(%.1f,%.1f,%.1f,0,%d)', m-1, val*dirs0(n_dir,1), val*dirs0(n_dir,2), val*dirs0(n_dir,3),freq);
        if n_dir == 1
            % after every loop through directions, switch to negative direction
            val = -val;
        end
    end

    % Fill b0
    dn = Ntotal/Nb0;
    for n=1:Nb0
        m = round(1+dn*(n-1));
        while ~isempty(dirs{m})
            m=m+1;
            if m>200
                error('cannot fill b0')
            end
        end
        dirs{m} = sprintf('Vector[%d]=(%.1f,%.1f,%.1f,2,0)', m-1, 0, 0, 0);
    end

    % Fill rest with pgse
    val = 1.0;
    n=1;
    for m=1:Ntotal
        if isempty(dirs{m})
            n_dir = mod(n,ndir)+1;
            dirs{m} = sprintf('Vector[%d]=(%.1f,%.1f,%.1f,2,0)', m-1, val*dirs0(n_dir,1), val*dirs0(n_dir,2), val*dirs0(n_dir,3));
            if n_dir == 1
                % after every loop through directions, switch to negative direction
                val = -val;
            end
            n=n+1;
        end
    end
    
    % Write out file
    fid = fopen( filename, 'wt' );
    fprintf( fid, '#Gradient scheme for diffusion dispersion (i.e., OGSE): ndir = %d, Navepgse=%d, Naveogse=%d, Nb0=%d, freq=%d\n\n\n',...
        ndir, Navepgse, Naveogse, Nb0, freq);
    fprintf( fid, '[directions=%d]\n\n\n', Ntotal );
    fprintf( fid, 'coordinatesystem = xyz\n\n' );
    fprintf( fid, 'normalisation = none\n\n\n' );
    for n=1:length(dirs)
        fprintf( fid, [dirs{n}, '\n'] );
    end
    fclose(fid);
    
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
    otherwise
        error('unknown number of directions')
    end
end