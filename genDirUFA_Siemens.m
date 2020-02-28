function out = genDirUFA_Siemens(Nhighlin, Nhighiso, Nmidlin, Nmidiso, Nlowlin, Nlowiso, bhigh, bmid, blow, filename, platform)
    % TODO: this should be a vector of N and b, to make it more general.


    if ismac
        setenv('PATH', [getenv('PATH') ':~/mrtrix3/bin']);
    end

    if nargin<11
        % 0: siemens
        % 1: bruker
        platform = 0;
    end
    if nargin<10 || isempty(filename)
        filename = 'dirs_uFA';
    end

    % Check for incompatibilities
    if (platform == 1) && (Nhighiso || Nmidiso || Nlowiso)
        warning('For bruker, can not specify different numbers of directions for linear and iso. Ignoring iso directions.')
        Nhighiso = 0;
        Nmidiso = 0;
        Nlowiso = 0;
    end

    Ntotal = Nhighlin + Nhighiso + Nmidlin + Nmidiso + Nlowlin + Nlowiso;
    out = zeros(Ntotal,2);

    %dirs = cell(Ntotal,1);
    dirs = zeros(Ntotal,5);
    isFilled = false(Ntotal,1);

    % Fill isohigh. Use alternating sign to get pos and neg eddy currents (more robust correction when you have both)
    % These are distributed evenly for gradient duty cycle reduction (this is the most demanding case)
    dn = Ntotal/Nhighiso;
    val = 1.0;
    for n=1:Nhighiso
        m = round(1+dn*(n-1));
        %dirs{m} = sprintf('Vector[%d]=(%.1f,%.1f,%.1f,1,0)', m-1, val, 0, 0);
        dirs(m,:) = [val 0 0 1 0];
        isFilled(m) = true;
        %val = -val;
        out(m,:) = [val^2, 1];
    end
    
    % Fill low evenly (may be advantageous for moco)
    if (Nlowlin+Nlowiso)>0
        if Nlowlin>0
            tmp = gendirs(Nlowlin,blow);
            tmp = tmp*sqrt(blow/bhigh);
        end
        dn = Ntotal/(Nlowlin+Nlowiso);
        val = sqrt(blow/bhigh);
        nl=1;
        ni=1;
        for n=1:(Nlowlin+Nlowiso)
            m0 = round(2+dn*(n-1));
            m=m0;
            % Find empty spot nearby
            mshift = 1;
            while (m>size(out,1)) || (m<1) || isFilled(m)
                if (m+mshift > 0) && (m+mshift <= size(out,1))
                    m=m0+mshift;
                end
                if mshift>0
                    mshift = mshift+1;
                end
                mshift = -mshift;
            end
            % Alternate between iso and lin
            if ((ni <= Nlowiso) && mod(n,2)) || (nl > Nlowlin)
                %dirs{m} = sprintf('Vector[%d]=(%.5f,%.5f,%.5f,1,0)', m-1, val, 0, 0);
                dirs(m,:) = [val 0 0 1 0];
                isFilled(m) = true;
                %val = -val;
                out(m,:) = [val^2, 1];
                ni = ni+1;
            elseif (nl <= Nlowlin)
                %dirs{m} = sprintf('Vector[%d]=(%.5f,%.5f,%.5f,2,0)', m-1, tmp(nl,1), tmp(nl,2), tmp(nl,3));
                dirs(m,:) = [tmp(nl,:) 2 0];
                isFilled(m) = true;
                out(m,:) = [sum(tmp(nl,:).^2), 2];
                nl=nl+1;
            end
        end
    end

    % highlin
    if Nhighlin>0
        tmp = gendirs(Nhighlin,bhigh);
        dn = Ntotal/Nhighlin;
        for n=1:Nhighlin
            m0 = round(1+dn*(n-1));
            m=m0;
            % Find empty spot nearby
            mshift = 1;
            while (m>size(out,1)) || (m<1) || isFilled(m)
                if (m+mshift > 0) && (m+mshift <= size(out,1))
                    m=m0+mshift;
                end
                if mshift>0
                    mshift = mshift+1;
                end
                mshift = -mshift;
            end
            %dirs{m} = sprintf('Vector[%d]=(%.5f,%.5f,%.5f,2,0)', m-1, tmp(n,1), tmp(n,2), tmp(n,3));
            dirs(m,:) = [tmp(n,:) 2 0];
            isFilled(m) = true;
            out(m,:) = [sum(tmp(n,:).^2), 2];
        end
    end
    
    % midiso
    if Nmidiso>0
        val = sqrt(bmid/bhigh);
        dn = Ntotal/Nmidiso;
        for n=1:Nmidiso
            m0 = round(1+dn*(n-1));
            m=m0;
            % Find empty spot nearby
            mshift = 1;
            while (m>size(out,1)) || (m<1) || isFilled(m)
                if (m+mshift > 0) && (m+mshift <= size(out,1))
                    m=m0+mshift;
                end
                if mshift>0
                    mshift = mshift+1;
                end
                mshift = -mshift;
            end
            %dirs{m} = sprintf('Vector[%d]=(%.5f,%.5f,%.5f,1,0)', m-1, val, 0, 0);
            dirs(m,:) = [val 0 0 1 0];
            isFilled(m) = true;
            %val = -val;
            out(m,:) = [val^2, 1];
        end
    end
    
    % midlin
    if Nmidlin>0
        tmp = gendirs(Nmidlin,bmid);
        tmp = tmp*sqrt(bmid/bhigh); % Scale to get bvalue right
        n = 1;
        for m=1:length(dirs)
            if ~isFilled(m)
                %dirs{m} = sprintf('Vector[%d]=(%.5f,%.5f,%.5f,2,0)', m-1, tmp(n,1), tmp(n,2), tmp(n,3));
                dirs(m,:) = [tmp(n,:) 2 0];
                isFilled(m) = true;
                out(m,:) = [sum(tmp(n,:).^2), 2];
                n=n+1;
            end
        end
    end
    
    if exist('tmp.txt', 'file')
        system('rm tmp.txt');
    end
    
    % Write out file
    switch platform
    case 0
        if ~strcmp(filename(end-3:end), '.dvs')
            filename = [filename, '.dvs'];
        end
        fid = fopen( filename, 'wt' );
        fprintf( fid, '#Gradient scheme for uFA: Nhighlin = %d, Nhighiso = %d, Nmidlin = %d, Nmidiso = %d, Nlowlin = %d, Nlowiso = %d, bmid/bhigh=%.2f, blow/bhigh=%.2f\n\n\n',...
            Nhighlin, Nhighiso, Nmidlin, Nmidiso, Nlowlin, Nlowiso, bmid/bhigh, blow/bhigh);
        fprintf( fid, '[directions=%d]\n\n\n', Ntotal );
        fprintf( fid, 'coordinatesystem = xyz\n\n' );
        fprintf( fid, 'normalisation = none\n\n\n' );
        for n=1:length(dirs)
            fprintf( fid, ['Vector[%d]=(%.5f,%.5f,%.5f,%d,%d)\n'], n-1, dirs(n,1), dirs(n,2), dirs(n,3), dirs(n,4), dirs(n,5) );
        end
        fclose(fid);
    case 1
        if ~strcmp(filename(end-3:end), '.dat')
            filename = sprintf('%s_shells_%d_%d_%d_dirs_%d_%d_%d.dat', filename, round(bhigh),...
                round(bmid), round(blow), Nhighlin, Nmidlin, Nlowlin);
        end
        fid = fopen( filename, 'wt' );
        fprintf(fid, '[directions=%d]\n', Ntotal);
        fprintf(fid, 'CoordinateSystem = xyz\n');
        fprintf(fid, 'Normalisation = unity\n');
        for n=1:length(dirs)
            fprintf( fid, ['Vector[%d] = ( %.5f, %.5f, %.5f )\n'], n-1, dirs(n,1), dirs(n,2), dirs(n,3) );
        end
        fclose(fid);
    otherwise
        error('unknown platform')
    end
    
    % Scale bvals
    out(:,1) = out(:,1)*bhigh;
    
end

function dirs = gendirs(ndir,bval)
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
    case 2
        % should only be done if b=0
        if bval>10
            error('Use more than 2 directions for b>0')
        end
        dirs = [1 0 0;
            -1 0 0];
    otherwise
        if ndir<10
            warning('Low number of directions. Suggested to use 3,4,6,or 9 directions for better spherical averaging.')
        end
        cmd = sprintf('dirgen -cartesian -force %d tmp.txt', ndir);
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