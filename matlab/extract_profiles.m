function extract_profiles(script_name, out_prefix)
% EXTRACT_PROFILES  Run one of the model scripts and save its final depth
% profiles as CSV, using the same index pairings as the script's own plots.
%
%   extract_profiles('PFMgCaSrcarb807_YesSW_YesXtal_14Ma_F','preferred')
%
% The scripts begin with "clear all", which would wipe this function's
% workspace, so a copy with that line commented out is written to a temporary
% file and run instead.
src  = fileread(which(script_name));
src  = regexprep(src, '(?m)^clear all;', '%clear all;');
src  = regexprep(src, '(?m)^clc;', '%clc;');
tmp  = [tempname '.m'];
fid  = fopen(tmp,'w'); fwrite(fid, src); fclose(fid);
[p,n] = fileparts(tmp); addpath(p); cleanup = onCleanup(@() rmpath(p));

set(0,'DefaultFigureVisible','off');
run(n);

c = size(depth,2)-1;
A = table(depth(:,c), 1000*Catot(2:end,c), 1000*Srtot(2:end,c), ...
          1000*Mgtot_s(2:end,c)./Catot_s(2:end,c), ...
          1000*Srtot_s(2:end,c)./Catot_s(2:end,c), ...
          d26Mg(2:end,c), d26Mg_stot(2:end,c), d44Ca(2:end,c), ...
    'VariableNames',{'depth_mbsf','Ca_pf_mM','Sr_pf_mM','MgCa_sed','SrCa_sed', ...
                     'd26Mg_pf','d26Mg_sed','d44Ca_pf'});
B = table(depth(1:end-1,c), 1000*Mgtot(3:end,c), ...
    'VariableNames',{'depth_mbsf','Mg_pf_mM'});
writetable(A, [out_prefix '_profiles.csv']);
writetable(B, [out_prefix '_Mg.csv']);
fprintf('%s: %d depth levels, %.0f to %.0f mbsf\n', out_prefix, height(A), ...
        min(depth(:,c)), max(depth(:,c)));
end
