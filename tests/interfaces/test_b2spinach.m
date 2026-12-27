% Test: interfaces/b2spinach | Bruker direct acquisition modes
% Checks the interpretation of padded Bruker fid and ser records. Syntax:
%
%                     result=test_b2spinach()
%
% Outputs:
%
%    result  - regression test result with explanatory messages

function result=test_b2spinach()

% State the physical target of the test
result=new_test_result('interfaces/b2spinach',...
                       'Bruker direct acquisition modes',...
                       'only quadrature components may be paired into complex samples.');

% Prepare two distinct records with 1024-byte block padding
folder=tempname();
mkdir(folder);
cleanup=onCleanup(@()rmdir(folder,'s'));
words=zeros(256,2);
words(1:4,:)=[1 5; 2 6; 3 7; 4 8];
expected=[1-2*1i 5-6*1i; 3-4*1i 7-8*1i];

% Exercise both binary file layouts
files={'fid','ser'};
for n=1:2

    % Declare the indirect dimension for the second data set
    if n==2
        writelines("##$TD= 2",fullfile(folder,'acqu2s'));
    end

    % Write one or two little-endian integer records
    file_id=fopen(fullfile(folder,files{n}),'w','ieee-le');
    fwrite(file_id,words(:,1:n),'int32');
    fclose(file_id);

    % Supply the acquisition parameters for single-channel detection
    params=["##$TD= 4"; "##$NC= 0"; "##$BYTORDA= 0"; "##$DTYPA= 0";...
            "##$PULPROG= <zg>"; "##$NUC1= <1H>"; "##$SFO1= 500";...
            "##$BF1= 500"; "##$SW= 10"];
    writelines([params; "##$AQ_mod= 0"],fullfile(folder,'acqus'));

    % Require a specific refusal of real time samples
    try
        b2spinach(folder);
        refused=false;
    catch err
        refused=contains(err.message,'QF');
    end
    result=test_true(result,[files{n} ' QF'],refused,...
                     'successive real samples are not quadrature pairs');

    % Change only the direct acquisition mode to DQD
    writelines([params; "##$AQ_mod= 3"],fullfile(folder,'acqus'));
    data=b2spinach(folder);
    result=test_true(result,[files{n} ' DQD'],data.npoints==2&&isequal(data.fid,expected(:,1:n)),...
                     'each FID preserves the Bruker imaginary sign and record order');

end

end

