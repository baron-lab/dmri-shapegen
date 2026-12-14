function G = readCaminoScheme(fname)
% Assume first line is a comment

fid = fopen( fname, 'r' );

tline = fgetl(fid); % Get rid of comment line
n=1;
while ~feof(fid)
  tline = fgetl(fid);
  G_a = sscanf(tline,'%f');
  G{n} = reshape(G_a(3:end),3,[]).';
  n=n+1;
end

end