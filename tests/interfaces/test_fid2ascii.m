% Test: interfaces/fid2ascii | ASCII FID export dimensions
% Checks that unsupported dimensions leave an existing export intact.
% Syntax:
%
%                     result=test_fid2ascii()
%
% Outputs:
%
%    result - file contents and open file identifier checks
%
% talos@spindynamics.org

function result=test_fid2ascii()

% Check consistency
grumble();

% Save an existing export for comparison
result=new_test_result('interfaces/fid2ascii','ASCII FID export dimensions',...
                       'unsupported dimensions must not overwrite an existing file.');
file_name=[tempname '.txt'];
fid2ascii(file_name,[1 2i]);
cleanup=onCleanup(@()delete(file_name));
original=fileread(file_name);
before=openedFiles();

% Require the dimensionality error before the destination is opened
rejected=false;
try
    fid2ascii(file_name,zeros(2,2,2,2));
catch err
    rejected=strcmp(err.message,'unsupported data dimensionality.');
end
result=test_true(result,'4-D rejection',rejected&&isequal(before,openedFiles())&&...
                 strcmp(original,fileread(file_name)),...
                 'the error must preserve the previous export and open file identifiers');

% A trailing singleton leaves eight points with real and imaginary rows
fid2ascii(file_name,zeros(2,2,2,1));
result=test_true(result,'3-D export',isequal(size(readmatrix(file_name)),[16 4])&&...
                 isequal(before,openedFiles()),...
                 'each row contains three indices and a value, and the file is closed');

end

% Consistency enforcement
function grumble()
end

