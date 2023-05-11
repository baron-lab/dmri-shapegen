function [out, dirs] = genDirSiemens(freqs, branks, bvals, dirs, aves, filename)
    %[out, dirs] = genDirSiemens(Niso, Nlin, b_all, filename, platform, sortType, doNormalize);
    % 
    % e.g., for a mixed OGSE/btensor scan
    %   freqs   = [0,                    0,        25];
    %   branks  = [1,                    3,        1];
    %   bvals   = {[0, 300, 1000, 2000], [2000],   [1000]};
    %   dirs    = {[6, 6,   25,   25],   [30],     [10]};   
    %   aves    = {[1, 1,   1,    1],    [1],      [3]};
    %
    % The waveform type is added to the direction table for our custom
    % sequence. Currently:
    %   type==0: OGSE (freq > 0)
    %   type==1: STE (brank = 3)
    %   type==2: PGSE

    if nargin == 0
        % For testing
        freqs   = [0,                    0,        25];
        branks  = [1,                    3,        1];
        bvals   = {[0, 300, 1000, 2000], [2000],   [1000]};
        dirs    = {[5, 6,   25,   25],   [30],     [10]};   
        aves    = {[1, 1,   1,    1],    [1],      [3]};
    end
    if nargin<6 || isempty(filename)
        filename = 'dirsOut';
    end

    % Loop through all waveform types and get most limiting case from each,
    % which helps with interleaving to mitigate gradient duty cycle. Also
    % determine the total number of directions and max b-value over PGSE
    % and isotropic encoding (OGSE b-value is handled separately)
    ND = 0;
    maxb = 0;
    for nw = 1:length(freqs)
        if freqs(nw)>0 && branks(nw)>1
            error('freq>0 and brank > 1 mutually exclusive')
        end
        ND = ND + sum(dirs{nw}.*aves{nw});
        if freqs(nw) == 0
            maxb = max(maxb, max(bvals{nw}));
        end
    end
    
    % Build direction table in arbitrary order. And extra column giving an
    % estimate of gradient utilization is added to help reorder later.
    dirsOut = [];
    for nw = 1:length(freqs)
        for nb = 1:length(bvals{nw})
            if freqs(nw)>0
                bscl = sqrt(bvals{nw}(nb)/max(bvals{nw}));
            else
                bscl = sqrt(bvals{nw}(nb)/maxb);
            end
            if branks(nw) == 3
                dirs_a = repmat([1 0 0], dirs{nw}(nb).*aves{nw}(nb), 1);
                % set in shape details and duty scaling factor
                scl = [1 0 4];
            else 
                dirs_a = [];
                for na = 1:aves{nw}(nb)
                    % Flipping negative sign for better eddy correction
                    dirs_a = [dirs_a;((-1)^na)*genDir(dirs{nw}(nb))];
                end
                % Scaling for efficient schemes
                if freqs(nw)>0 || all(branks<3)
                    dirs_a = dirs_a/max(abs(dirs_a(:))); 
                end
                % set shape details and duty scaling factor
                if freqs(nw)>0
                    scl = [0 freqs(nw) 4];
                else
                    scl = [2 0 1];
                end
            end
            % Scaling for b-value
            dirs_a = bscl*dirs_a;
            % Add in shape details
            dirs_a = [dirs_a, scl(1)*ones(size(dirs_a,1),1), scl(2)*ones(size(dirs_a,1),1)];
            % Duty cycle factor. 
            dirs_a = [dirs_a, scl(3)*bscl*ones(size(dirs_a,1),1)];
            dirsOut = [dirsOut;dirs_a];
        end
    end
    
    % Reordering. Distribute the shell with max duty cycle, then distribute
    % b0, then randomize the rest
    dirsOut2 = zeros(size(dirsOut,1),5);
    inds1 = find(abs(dirsOut(:,6) - max(dirsOut(:,6)))<0.25);
    inds2 = round(linspace(2,size(dirsOut,1),length(inds1)));
    inds1 = inds1(randperm(length(inds1))); % Randomize order
    dirsOut2(inds2,:) = dirsOut(inds1,1:5);
    % b0
    inds1_b0 = find(dirsOut(:,6)<0.2);
    inds2_b0 = round(linspace(1,size(dirsOut,1)-1,length(inds1_b0)));
    % Find distributed positions for b0 that do not overlap with already
    % filled
    for n=1:length(inds2_b0)  
        skipped = 0;
        n2 = inds2_b0(n);
        while any(inds2 == n2) 
            n2 = n2+1;
            if n<length(inds2_b0)
                endInd = inds2_b0(n+1);
            else
                endInd = size(dirsOut,1)+1;
            end
            if n2>=endInd
                skipped = 1;
                break;
            end
        end
        if ~skipped
            inds2_b0(n) = n2;
        else
            inds2_b0(n) = -1;
        end
    end
    inds1_b0 = inds1_b0(inds2_b0>0);
    inds2_b0 = inds2_b0(inds2_b0>0);
    dirsOut2(inds2_b0,:) = dirsOut(inds1_b0,1:5);
    % Randomly fill in the rest of the images
    inds1_f = 1:size(dirsOut2,1);
    inds2_f = 1:size(dirsOut2,1);
    inds1_f([inds1(:);inds1_b0(:)]) = -1;
    inds2_f([inds2(:);inds2_b0(:)]) = -1;
    inds1_f = inds1_f(inds1_f>0);
    inds2_f = inds2_f(inds2_f>0);
    inds1_f = inds1_f(randperm(length(inds1_f)));
    dirsOut2(inds2_f,:) = dirsOut(inds1_f,1:5);
    dirsOut = dirsOut2;
    clear inds* dirsOut2

    % Error checking
    if size(dirsOut,1)~=ND
        error('Number of directions mismatch');
    end
    
    % Write out file
    if length(filename)<4 || ~strcmp(filename(end-3:end), '.dvs')
        filename = [filename, '.dvs'];
    end
    fid = fopen( filename, 'wt' );
    % Start with info
    fprintf( fid, '#Gradient scheme:\n# freqs = ' );
    for n=1:length(freqs)
        fprintf( fid, '%d, ', freqs(n) );
    end
    fprintf( fid, '\n# branks = ');
    for n=1:length(branks)
        fprintf( fid, '%d, ', branks(n) );
    end
    fprintf( fid, '\n# b = ');
    writeBval(bvals,fid);
    fprintf( fid, '\n# dirs = ');
    writeBval(dirs,fid);
    fprintf( fid, '\n# aves = ');
    writeBval(aves,fid);
    
    fprintf( fid, '\n\n\n' );
    fprintf( fid, '[directions=%d]\n\n\n', size(dirsOut,1) );
    fprintf( fid, 'coordinatesystem = xyz\n\n' );
    fprintf( fid, 'normalisation = none\n\n\n' );
    if any(branks>2.5) || any(freqs>1)
        for n=1:size(dirsOut,1)
            fprintf( fid, 'Vector[%d]=(%.5f,%.5f,%.5f,%d,%d)\n', n-1, dirsOut(n,1), dirsOut(n,2), dirsOut(n,3), dirsOut(n,4), dirsOut(n,5) );
        end
    else
        % No need to use extra columns for no special waveforms
        for n=1:size(dirsOut,1)
            fprintf( fid, 'Vector[%d]=(%.5f,%.5f,%.5f)\n', n-1, dirsOut(n,1), dirsOut(n,2), dirsOut(n,3) );
        end
    end
    fclose(fid);
 
end

function writeBval(in,fid)
    for n=1:length(in)
        fprintf(fid, '[');
        for nb = 1:length(in{n})
            fprintf( fid, '%d, ', in{n}(nb) );
        end
        fprintf(fid, '], ');
    end
end
