function genDirUFA_Siemens(Nhighlin, Nhighiso, Nmidlin, Nmidiso, Nlowlin, Nlowiso, bhigh, bmid, blow, filename)

    if nargin<10
        filename = 'dirs_uFA.dvs';
    end

    Ntotal = Nhighlin + Nhighiso + Nmidlin + Nmidiso + Nlowlin + Nlowiso;

    dirs = cell(Ntotal,1);

    % Fill isohigh. Use alternating sign to get pos and neg eddy currents (more robust correction when you have both)
    % These are distributed evenly for gradient duty cycle reduction (this is the most demanding case)
    dn = Ntotal/Nhighiso;
    val = 1.0;
    for n=1:Nhighiso
        m = round(1+dn*(n-1));
        dirs{m} = sprintf('Vector[%d]=(%.1f,%.1f,%.1f,1,0)', m-1, val, val, val);
        val = -val;
    end

    % Fill rest (will randomize later) 
    dirsRest = cell(Ntotal-Nhighiso,1);
    m = 1;
    % midiso
    if Nmidiso>0
        val = sqrt(bmid/bhigh);
        for n=1:Nmidiso
            dirsRest{m} = sprintf('(%.5f,%.5f,%.5f,1,0)', val, val, val);
            val = -val;
            m=m+1;
        end
    end
    % lowiso
    if Nlowiso>0
        val = sqrt(blow/bhigh);
        for n=1:Nlowiso
            dirsRest{m} = sprintf('(%.5f,%.5f,%.5f,1,0)', val, val, val);
            val = -val;
            m=m+1;
        end
    end
    % highlin
    if Nhighlin>0
        tmp = gendirs(Nhighlin);
        for n=1:Nhighlin
            dirsRest{m} = sprintf('(%.5f,%.5f,%.5f,2,0)', tmp(n,1), tmp(n,2), tmp(n,3));
            m=m+1;
        end
    end
    % midlin
    if Nmidlin>0
        tmp = gendirs(Nmidlin);
        tmp = tmp*sqrt(bmid/bhigh); % Scale to get bvalue right
        for n=1:Nlowlin
            dirsRest{m} = sprintf('(%.5f,%.5f,%.5f,2,0)', tmp(n,1), tmp(n,2), tmp(n,3));
            m=m+1;
        end
    end
    % lowlin
    if Nlowlin>0
        tmp = gendirs(Nlowlin);
        tmp = tmp*sqrt(blow/bhigh); % Scale to get bvalue right
        for n=1:Nlowlin
            dirsRest{m} = sprintf('(%.5f,%.5f,%.5f,2,0)', tmp(n,1), tmp(n,2), tmp(n,3));
            m=m+1;
        end
    end
    if exist('tmp.txt', 'file')
        system('rm tmp.txt');
    end
    % Randomize
    inds = randperm(Ntotal-Nhighiso);
    
    % Add to main cell array
    m=1;
    for n=1:length(dirs)
        if isempty(dirs{n})
            dirs{n} = [sprintf('Vector[%d]=',n-1), dirsRest{inds(m)}];
            m=m+1;
        end
    end
    
    % Write out file
    fid = fopen( filename, 'wt' );
    fprintf( fid, '#Gradient scheme for uFA: Nhighlin = %d, Nhighiso = %d, Nmidlin = %d, Nmidiso = %d, Nlowlin = %d, Nlowiso = %d, bmid/bhigh=%.2f, blow/bhigh=%.2f\n\n\n',...
        Nhighlin, Nhighiso, Nmidlin, Nmidiso, Nlowlin, Nlowiso, bmid/bhigh, blow/bhigh);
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
    otherwise
        if ndirs<10
            warning('Low number of directions. Suggested to use 3,4,6,or 9 directions for better spherical averaging.')
        end
        cmd = sprintf('dirgen -cartesian -force %d tmp.txt', ndirs);
        [status, output] = system(cmd);
        if status
            fprintf(['mrtrix dirgen failed. Could be due to it trying to use a matlab version of a shared library. ',...
            'To fix, make an exclude directory where offending file lives and move it into it. The offending '....
            'file will be identified in below dirgen error message if this is the case.\n'])
            error(output)
        end
        f = fopen('tmp.txt','r');
        dirs = fscanf(f,'%f');
        fclose(f);
        dirs = reshape(dirs, 3, [])';
    end
end