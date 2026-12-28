% Test: interfaces/bruker_stride | Bruker record lengths
% Checks padded and unpadded Bruker ser imports. Syntax:
%
%                    result=test_bruker_stride()
%
% Outputs:
%
%    result  - regression test result with explanatory messages

function result=test_bruker_stride()

% State the physical target of the test
result=new_test_result('interfaces/bruker_stride',...
                       'Bruker record lengths',...
                       'both sampled fids must survive the removal of block padding.');

% Prepare a quadrature acquisition with half-block records
folder=tempname();
mkdir(folder);
cleanup=onCleanup(@()rmdir(folder,'s'));
params=["##$TD= 128"; "##$NC= 0"; "##$BYTORDA= 0"; "##$DTYPA= 0";...
        "##$PULPROG= <zg>"; "##$NUC1= <1H>"; "##$SFO1= 500";...
        "##$BF1= 500"; "##$SW= 10"; "##$AQ_mod= 3"];
writelines(params,fullfile(folder,'acqus'));

% Distinguish the two fids by their first samples
words=zeros(256,2);
words(1,:)=[1 2];
expected=words(1:2:128,:);

% Exercise uniform and non-uniform sampling
for n=1:2

    % Declare the grid and the sampled increments
    if n==1
        writelines("##$TD= 2",fullfile(folder,'acqu2s'));
    else
        writelines("##$TD= 4",fullfile(folder,'acqu2s'));
        writelines(["0"; "2"],fullfile(folder,'nuslist'));
    end

    % Write each layout and check both columns
    for k=[128 256]

        % Store the records with the selected stride
        file_id=fopen(fullfile(folder,'ser'),'w','ieee-le');
        fwrite(file_id,words(1:k,:),'int32');
        fclose(file_id);

        % Check the decoded samples and the number of records
        data=b2spinach(folder);
        result=test_true(result,sprintf('grid %d stride %d',2*n,k),...
                         isequal(data.fid,expected)&&(data.fids_in_file==2),...
                         'both fids must be returned in acquisition order');

    end

end

% Acquire two States components at each scheduled increment
writelines(["##$TD= 8"; "##$FnMODE= 4"],fullfile(folder,'acqu2s'));
file_id=fopen(fullfile(folder,'ser'),'w','ieee-le');
fwrite(file_id,repmat(words(1:128,:),1,2),'int32');
fclose(file_id);
data=b2spinach(folder);
result=test_true(result,'States pairs',isequal(data.fid,[expected expected]),...
                 'both quadrature components must survive at each increment');

end

