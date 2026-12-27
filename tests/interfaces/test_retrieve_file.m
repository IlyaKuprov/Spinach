% Test: interfaces/retrieve_file | interrupted dataset refresh
% Checks that a failed transfer preserves the previous dataset and
% that a complete transfer replaces it. Syntax:
%
%                    result=test_retrieve_file()
%
% Outputs:
%
%     result - regression test result with explanatory messages

function result=test_retrieve_file()

% State the file integrity requirement
result=new_test_result('interfaces/retrieve_file','interrupted dataset refresh',...
                       'only complete transfers may replace an existing dataset.');

% Isolate the dataset and the offline websave substitute
folder=tempname();
mkdir(folder);
cleanup=onCleanup(@()rmdir(folder,'s'));
dataset=fullfile(folder,'data.mat');
writelines("original",dataset);

% Simulate a write followed by a broken connection or an appended extension
stub=["function file=websave(file,url)"
      "if endsWith(url,'broken')"
      "    writelines('partial',file);"
      "    error('test:broken','interrupted transfer');"
      "end"
      "file=[file '.html'];"
      "writelines('complete',file);"
      "end"];
writelines(stub,fullfile(folder,'websave.m'));
old_path=path();
restore=onCleanup(@()path(old_path));
addpath(folder);

% Check the original exception and the contents left on disk
failed=false;
try
    retrieve_file('https://example.org/broken','data.mat',folder);
catch err
    failed=strcmp(err.identifier,'test:broken');
end
result=test_true(result,'transfer failure',failed,'the transfer error must propagate');
result=test_true(result,'original data',strcmp(strtrim(fileread(dataset)),'original'),...
                 'partial data must not replace a usable file');
result=test_true(result,'failure cleanup',numel(dir(folder))==4,...
                 'only the dataset and substitute should remain');

% Check successful replacement under the requested name
saved=retrieve_file('https://example.org/complete','data.mat',folder);
result=test_true(result,'replacement',strcmp(saved,dataset)&&strcmp(strtrim(fileread(saved)),'complete'),...
                 'the returned path must hold the complete response');
result=test_true(result,'success cleanup',numel(dir(folder))==4,...
                 'no staging files should remain after publication');

end

