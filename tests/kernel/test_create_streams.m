% Test: kernel/create_streams | Report and caller file ownership
% Checks that creating a second system preserves open files. Syntax:
%
%                  result=test_create_streams()
%
% Outputs:
%
%    result - file identity and message routing checks
%
% talos@spindynamics.org

function result=test_create_streams()

% Check both file identities before writing through either identifier
result=new_test_result('kernel/create_streams','Report and caller file ownership',...
                       'A new system must leave existing streams alone.');

% Open a proton report and an independent caller file
sys.isotopes={'1H'}; sys.magnet=9.4; sys.disable={'hygiene'};
sys.parallel={'local',1}; sys.parprops={};
log_file=tempname; data_file=tempname;
sys.output=log_file; spin_system=create(sys);
log_id=spin_system.sys.output;
log_guard=onCleanup(@()remove_file(log_id,log_file));
data_id=fopen(data_file,'w');
data_guard=onCleanup(@()remove_file(data_id,data_file));

% Construct another system without opening a new report
sys.output='hush'; create(sys);
result=test_true(result,'report file',strcmp(fopen(log_id),log_file),...
                 'the original report identifier still names the report');
result=test_true(result,'caller file',strcmp(fopen(data_id),data_file),...
                 'the caller identifier still names the data file');

% Never write through stale identifiers
if ~isempty(result.failures), return; end

% Check that the two messages reach only their intended destinations
report(spin_system,'proton marker'); fprintf(data_id,'caller marker');
fclose(log_id); fclose(data_id);
messages=fileread(log_file);
result=test_true(result,'message routing',contains(messages,'proton marker')&&...
                 ~contains(messages,'caller marker')&&strcmp(fileread(data_file),'caller marker'),...
                 'the original report and caller output remain separate');

end

% Remove a test file even if the test failed before closing it
function remove_file(file_id,file_name)

% Close only the original stream
if strcmp(fopen(file_id),file_name), fclose(file_id); end

% Delete the temporary file
delete(file_name);

end

