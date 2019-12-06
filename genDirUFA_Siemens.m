function genDirUFA_Siemens(Nhighlin, Nhighiso, Nlowlin, Nlowiso, Nb0, bhigh, blow, filename)

    if nargin<8
        filename = 'dirs_uFA.dvs';
    end

    Ntotal = Nhighlin + Nhighiso + Nlowlin + Nlowiso + Nb0;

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
    % lowiso
    val = sqrt(blow/bhigh);
    for n=1:Nlowiso
        dirsRest{m} = sprintf('(%.5f,%.5f,%.5f,1,0)', val, val, val);
        val = -val;
        m=m+1;
    end
    % highlin
    cmd = sprintf('dirgen -cartesian -force %d tmp.txt', Nhighlin);
    [status, output] = system(cmd);
    if status
        fprintf(['mrtrix dirgen failed. Could be due to it trying to use a matlab version of a shared library. ',...
        'To fix, make an exclude directory where offending file lives and move it into it. The offending '....
        'file will be identified in below dirgen error message if this is the case.\n'])
        error(output)
    end
    f = fopen('tmp.txt','r');
    tmp = fscanf(f,'%f');
    fclose(f);
    tmp = reshape(tmp, 3, [])';
    for n=1:Nhighlin
        dirsRest{m} = sprintf('(%.5f,%.5f,%.5f,2,0)', tmp(n,1), tmp(n,2), tmp(n,3));
        m=m+1;
    end
    % lowlin
    cmd = sprintf('dirgen -cartesian -force %d tmp.txt', Nlowlin);
    [status, output] = system(cmd);
    if status
        fprintf(['mrtrix dirgen failed. Could be due to it trying to use a matlab version of a shared library. ',...
        'To fix, make an exclude directory where offending file lives and move it into it. The offending '....
        'file will be identified in below dirgen error message if this is the case.\n'])
        error(output)
    end
    f = fopen('tmp.txt','r');
    tmp = fscanf(f,'%f');
    fclose(f);
    tmp = reshape(tmp, 3, [])';
    tmp = tmp*sqrt(blow/bhigh); % Scale to get bvalue right
    for n=1:Nlowlin
        dirsRest{m} = sprintf('(%.5f,%.5f,%.5f,2,0)', tmp(n,1), tmp(n,2), tmp(n,3));
        m=m+1;
    end
    system('rm tmp.txt');
    % b0
    for n=1:Nb0
        dirsRest{m} = '(0.0,0.0,0.0,2,0)';
        m=m+1;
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
    fprintf( fid, '#Gradient scheme for uFA: Nhighlin = %d, Nhighiso = %d, Nlowlin = %d, Nlowiso = %d, Nb0 = %d, blow/bhigh=%.2f\n\n\n',...
        Nhighlin, Nhighiso, Nlowlin, Nlowiso, Nb0, blow/bhigh);
    fprintf( fid, '[directions=%d]\n\n\n', Ntotal );
    fprintf( fid, 'coordinatesystem = xyz\n\n' );
    fprintf( fid, 'normalisation = none\n\n\n' );
    for n=1:length(dirs)
        fprintf( fid, [dirs{n}, '\n'] );
    end
    fclose(fid);
    
end