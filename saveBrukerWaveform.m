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
G = G./max(G(:));

% Error checks
if dt<10e-6
  error('Time sampling must be 10us or greater')
end
tmp = abs(diff(G,1));
if any(tmp(:)>dt/risetimelim)
  error('Slew rate higher than limit. risetime: %g, risetimeLim: %g', dt/max(tmp(:)), risetimelim)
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
fprintf(fid, '##NPOINTS= %d\n', size(G,1));
fprintf(fid, '##DURATION= 0.012\n', size(G,1)*dt);
fprintf(fid, '##DIRECTIONVEC= %d %d %d\n', dvec);
fprintf(fid, '##XYDATA= (T X Y Z)\n');

% Add gradient shape
fprintf(fid, '%f %f %f\n', G);

% Add last line
fprintf(fid, '##END\n');
fclose(fid);

end
