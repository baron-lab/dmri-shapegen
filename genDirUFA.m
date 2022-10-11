function [out, dirs] = genDirUFA(Niso, Nlin, b_all, filename, platform, sortType, doNormalize)

    if ismac
        setenv('PATH', [getenv('PATH') ':~/mrtrix3/bin']);
    end

    % Constant for the maximum number of types of waveforms on the siemens
    % system. Currently:
    %   type==0: OGSE
    %   type==1: isotropic encoding
    %   type==2: PGSE
    maxTypeInd = 2;
    
    if nargin<7 
        % Whether to make all directions have max norm of 1
        doNormalize = 0;
    end
    if nargin<6 || isempty(sortType)
        sortType = 1;
    end
    if nargin<5 || isempty(platform)
        % 0: siemens baron seq
        % 1: bruker baron seq
        % 2: siemens product seq
        % 3: bruker product seq
        platform = 0;
    end
    if nargin<4 || isempty(filename)
        filename = 'dirs_uFA';
    end

    % Check for incompatibilities
    if (platform == 1) && (any(Niso) && any(Niso~=Nlin))
        warning('For bruker, can not specify different numbers of directions for linear and iso. Ignoring iso directions.')
    end
    if platform == 1 || platform == 3
        Niso = zeros(size(Nlin));
    end

    Ntotal = sum(Niso) + sum(Nlin);
    Nshells = length(b_all);
    bmax = max(b_all);
    Niso = Niso(:);
    Nlin = Nlin(:);
    b_all = b_all(:);

    % Alternative between high and low b to distribute heating
    switch sortType
        case 1
            warning('sort1 not recommended for new studies - sortType = 2 is recommended')
            [dirs, out] = sort1(b_all,Niso,Nlin);
        case 2
            [dirs, out] = sort2(b_all,Niso,Nlin);
        otherwise
            error('unknown sorttype')
    end

    % Scale so that max grad is 1 on any channel (allows for efficient schemes like 4 or 6 dirs)
    % Treat each type differently, since b is scaled for each type
    % separately on siemens
    if ~doNormalize
        for type_n = 0:maxTypeInd
            tinds = dirs(:,4) == type_n;
            if any(tinds)
                dirs_a = dirs(tinds,1:3);
                dirs(tinds,1:3) = dirs(tinds,1:3)/max(abs(dirs_a(:)));
            end
        end
    end
  
    % Clean up left-over tmp files from gendirs
    if exist('tmp.txt', 'file')
        system('rm tmp.txt');
    end
    
    % Write out file
    if platform == 0 || platform == 2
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
        if platform == 0
            for n=1:size(dirs,1)
                fprintf( fid, 'Vector[%d]=(%.5f,%.5f,%.5f,%d,%d)\n', n-1, dirs(n,1), dirs(n,2), dirs(n,3), dirs(n,4), dirs(n,5) );
            end
        else
            for n=1:size(dirs,1)
                fprintf( fid, 'Vector[%d]=(%.5f,%.5f,%.5f)\n', n-1, dirs(n,1), dirs(n,2), dirs(n,3) );
            end
        end
        fclose(fid);
    elseif platform == 1 || platform == 3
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
        if platform == 1
            for n=1:size(dirs,1)
                fprintf( fid, ['Vector[%d] = ( %.5f, %.5f, %.5f, %d )\n'], n-1, dirs(n,1), dirs(n,2), dirs(n,3), dirs(n,4) );
            end
        else
            for n=1:size(dirs,1)
                fprintf( fid, ['Vector[%d] = ( %.5f, %.5f, %.5f )\n'], n-1, dirs(n,1), dirs(n,2), dirs(n,3) );
            end
        end
        fclose(fid);
    else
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
        if bval>10
            warning('Use more than 2 directions for b>0')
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
        dirs = zeros(ndir,3);
        nline=1;
        f = fopen('tmp.txt','r');
        while ~feof(f)
            tline = fgetl(f);
            if ~contains(tline,'#')
                dirs(nline,:) = sscanf(tline,'%f');
                nline = nline+1;
            end
        end
        fclose(f);
    end
    dirs = dirs/max(sqrt(sum(dirs.^2,2)));
end

function [dirs,out] = sort1(b_all,Niso,Nlin)
    Nshells = length(b_all);
    Ntotal = sum(Niso) + sum(Nlin);
    out = zeros(Ntotal,2);
    dirs = zeros(Ntotal,5);
    isFilled = false(Ntotal,1);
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
            val = val*sqrt(b_comb(currInd)/max(b_all(:)));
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
end

function [dirs,out] = sort2(b_all,Niso,Nlin)
    % Here we distribute directions starting with the highest b-value and
    % working down. Alternate between iso and lin
    Nshells = length(b_all);
    Ntotal = sum(Niso) + sum(Nlin);
    out = zeros(Ntotal,2);
    dirs = zeros(Ntotal,5);
    isFilled = false(Ntotal,1);
    % Append all of iso and linear together
    [b_comb, indsort] = sort(b_all,'descend');
    Niso_c = Niso(indsort);
    Nlin_c = Nlin(indsort);
    % Go with decreasing b-values to distribute heating. However, start
    % with b0.
    inds = [Nshells, 1:Nshells-1]; 
    for nSh = 1:Nshells
        currInd = inds(nSh);
        for nshape=1:2
            if nshape==1
                N_comb = Niso_c;
            else
                N_comb = Nlin_c;
            end
            if N_comb(currInd) > 0
                if nshape==1
                    % isotropic encoding
                    val = repmat([1 0 0], [N_comb(currInd) 1]);
                    typeFlag = 1;
                else
                    % linear encoding
                    val = gendirs(N_comb(currInd),b_comb(currInd));
                    typeFlag = 2;
                end
                val = val*sqrt(b_comb(currInd)/max(b_all(:)));
                dn = Ntotal/N_comb(currInd);
                for n = 1:N_comb(currInd)
                    % Find empty spot nearby
                    m0 = round(find(~isFilled,1) + dn*(n-1)); % should be first non-filled entry?
                    m=m0;
                    mshift = 1;
                    nrep = 0;
                    while (m>size(out,1)) || (m<1) || isFilled(m)
                        if (m0+mshift > 0) && (m0+mshift <= size(out,1))
                            m=m0+mshift;
                        end
                        if mshift>0
                            mshift = mshift+1;
                        end
                        mshift = -mshift;
                        %fprintf('%d..',m);
                        nrep = nrep+1;
                        if nrep>3*length(isFilled)
                            error('Too many iterations')
                        end
                    end
                    % Fill in dirs
                    dirs(m,:) = [val(n,:) typeFlag 0];
                    out(m,:) = [b_comb(currInd), typeFlag];
                    isFilled(m) = true;
                end
            end
        end
    end
end
