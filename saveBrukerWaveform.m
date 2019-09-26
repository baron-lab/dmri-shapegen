function saveBrukerWaveform(filename,G,dt,bfact,dvec,risetimelim)

if nargin<4
  bfact = [];
end
if nargin<5
  dvec = [0 0 1];
end
if nargin<6
  % Use XMR gradient as limiter
  risetimelim = 185; % microseconds
end
risetimelim = risetimelim*10^-6;

% Get user
if ismac || isunix
  username = getenv('USER');
elseif ispc
  username = getenv('username');
else
  error('Unknown system')
end

% Normalize
if iscell(G)
  if (size(G{1},1) ~= size(G{2},1)) || (length(G) > 2)
    error('G improperly defined')
  end
  maxG = max(max(G{1}(:)), max(G{2}(:)));
  nG = size(G{1},1);
  G{1} = G{1}./maxG;
  G{2} = G{2}./maxG;
else
  G = G./max(G(:));
  nG = size(G,1);
end

% Error checks
if dt<11e-6
  error('Time sampling must be 11us or greater')
end
if iscell(G)
  tmp = [abs(diff(G{1},1)); abs(diff(G{2},1))];
else
  tmp = abs(diff(G,1));
end
if any(tmp(:)>dt/risetimelim/sqrt(3)) % sqrt(3) factor protects against rotations
  error('Slew rate higher than limit. risetime: %g, risetimeLim: %g', dt/max(tmp(:)), risetimelim/sqrt(3))
end

% Open file and add first line
fid = fopen( filename, 'wt' );
fprintf( fid, 'VERSION: GRADIENT_WAVEFORM\n');

% Add preamble
fprintf(fid, '##TITLE= Custom DTI Waveform\n');
fprintf(fid, '##JCAMP-DX= 5.00 Bruker JCAMP library\n');
fprintf(fid, '##DATA TYPE= Shape Data\n');
fprintf(fid, '##ORIGIN= BaronLab\n');
fprintf(fid, '##OWNER= %s\n', username);
fprintf(fid, '##DATE= %s\n', datestr(now,'mm-dd-yy'));
fprintf(fid, '##TIME= %s\n', datestr(now,'HH:MM:SS'));
if ~isempty(bfact)
  fprintf(fid, '##BFACTOR= %f\n', bfact);
end
fprintf(fid, '##NPOINTS= %d\n', nG);
fprintf(fid, '##DURATION= %f\n', nG*dt);
fprintf(fid, '##DIRECTIONVEC= %d %d %d\n', dvec);
fprintf(fid, '##XYDATA= (T X Y Z)\n');

% Add gradient shape
if iscell(G)
  fprintf(fid, '%f %f %f\n', G{1}');
  fprintf(fid, '##XYDAT2= (T X Y Z)\n');
  fprintf(fid, '%f %f %f\n', G{2}');
else
  fprintf(fid, '%f %f %f\n', G');
end

% Add last line
fprintf(fid, '##END\n');
fclose(fid);

end
