% Test: interfaces/v2spinach | Varian quadrature status
% Checks that both headers mark the samples as complex before
% consecutive observations are paired. Syntax:
%
%                   result=test_v2spinach()
%
% Outputs:
%
%     result  - regression test result with explanatory messages

function result=test_v2spinach()

% Prepare a temporary Varian experiment directory
result=new_test_result('interfaces/v2spinach','Varian quadrature status',...
                       'Only complex traces contain quadrature pairs.');
folder=tempname();
mkdir(folder);
cleanup=onCleanup(@()rmdir(folder,'s'));

% Supply the acquisition parameters required by the reader
file_id=fopen(fullfile(folder,'procpar'),'wt');
names={'arraydim','sfrq','at','sw','rfp','rfl'};
values=[1 500 0.002 1000 0 0];
for n=1:numel(names)
    fprintf(file_id,'%s 1 1 0 0 0 0 0 0 1 64\n1 %g\n0\n',names{n},values(n));
end
fclose(file_id);

% Vary the file and block flags, including the signed word 0x8011
flags=[1 1; 1 17; 17 1; 17 17; -32751 -32751];
for n=1:size(flags,1)

    % Write one big-endian block with four stored samples
    file_id=fopen(fullfile(folder,'fid'),'w','b');
    fwrite(file_id,[1 1 4 2 8 36],'int32');
    fwrite(file_id,[0 flags(n,1)],'int16');
    fwrite(file_id,1,'int32');
    fwrite(file_id,[0 flags(n,2) 1 0],'int16');
    fwrite(file_id,1,'int32');
    fwrite(file_id,zeros(1,4),'single');
    fwrite(file_id,[1 2 3 4],'int16');
    fclose(file_id);

    % Check the public importer and file ownership on both paths
    before=openedFiles();
    try
        data=v2spinach(folder);
        passed=(n>3)&&(data.npoints==2)&&isequal(data.fid,[1+2i;3+4i]);
    catch err
        passed=(n<=3)&&startsWith(err.message,'real-only fid');
    end
    label=sprintf('file %d, block %d',flags(n,:));
    result=test_true(result,label,passed&&isequal(before,openedFiles()),...
                     'only quadrature samples are paired and the file is closed.');

end

end

