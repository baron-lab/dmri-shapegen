function out = genDirUFA(Niso, Nlin, b_all, filename, platform)

    if ismac
        setenv('PATH', [getenv('PATH') ':~/mrtrix3/bin']);
    end

    if nargin<5
        % 0: siemens
        % 1: bruker
        platform = 0;
    end
    if nargin<4 || isempty(filename)
        filename = 'dirs_uFA';
    end

    % Check for incompatibilities
    if (platform == 1) && any(Niso)
        warning('For bruker, can not specify different numbers of directions for linear and iso. Ignoring iso directions.')
        Niso = zeros(size(Niso));
    end

    Ntotal = sum(Niso) + sum(Nlin);
    out = zeros(Ntotal,2);
    dirs = zeros(Ntotal,5);
    isFilled = false(Ntotal,1);
    Nshells = length(b_all);
    bmax = max(b_all);
    Niso = Niso(:);
    Nlin = Nlin(:);
    b_all = b_all(:);

    % Append all of iso and linear together
    [b_comb, indsort] = sort(b_all,'descend');
    b_comb = [b_comb(:); b_comb(:)];
    N_comb = [Niso(indsort); Nlin(indsort)];
    % Alternate been max and min b-values to distribute grad heating
    inds = upsample(1:Nshells,2,0) + upsample(2*Nshells:-1:Nshells+1,2,1); 
    for nSh = 1:2*Nshells
        currInd = inds(nSh);
        if N_comb(currInd) > 0
            if currInd > Nshells
                % linear encoding
                val = gendirs(N_comb(currInd),b_comb(currInd));
                typeFlag = 2;
            else
                % isotropic encoding
                val = repmat([1 0 0], [N_comb(currInd) 1]);
                typeFlag = 1;
            end
            val = val*sqrt(b_comb(currInd)/bmax);
            dn = Ntotal/N_comb(currInd);
            for n = 1:N_comb(currInd)
                % Find empty spot nearby
                m0 = round(1+dn*(n-1));
                m=m0;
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
                % Fill in dirs
                dirs(m,:) = [val(n,:) typeFlag 0];
                out(m,:) = [b_comb(currInd), typeFlag];
                isFilled(m) = true;
            end
        end
    end
  
    % Clean up left-over tmp files from gendirs
    if exist('tmp.txt', 'file')
        system('rm tmp.txt');
    end
    
    % Write out file
    switch platform
    case 0
        if length(filename)<4 || ~strcmp(filename(end-3:end), '.dvs')
            filename = [filename, '.dvs'];
        end
        fid = fopen( filename, 'wt' );
        fprintf( fid, '#Gradient scheme for uFA: Niso = ' );
        for n=1:length(Niso)-1
            fprintf( fid, '%d,', Niso(n) );
        end
        fprintf( fid, '%d; Nlin = ', Niso(end) );
        for n=1:length(Nlin)-1
            fprintf( fid, '%d,', Nlin(n) );
        end
        fprintf( fid, '%d; b = ', Nlin(end) );
        for n=1:length(b_all)-1
            fprintf( fid, '%d,', b_all(n) );
        end
        fprintf( fid, '%d\n\n\n', b_all(end) );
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
        filename = sprintf('%s_shells', filename);
        for n=1:length(b_all)
            filename = [filename, sprintf('_%d', round(b_all(n)))];
        end
        filename = [filename, '_dirs'];
        for n=1:length(Nlin)
            filename = [filename, sprintf('_%d', Nlin(n))];
        end
        filename = [filename, '.dat'];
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

function dirs = gendirs(ndir,bval)
    % NB: all directions schemes are normalized due to b-value scaling assumptions.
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