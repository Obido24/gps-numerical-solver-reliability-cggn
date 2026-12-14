function paths=jgst_project()
% Root discovery is relative or explicitly overridden, never user-profile based.
package=fileparts(fileparts(mfilename('fullpath')));
root=getenv('JGST_PROJECT_ROOT');
if isempty(root),root=fileparts(fileparts(package));end
paths=struct('package',package,'root',root, ...
 'troposphere',fullfile(root,'data','reference_inputs','troposphere'), ...
 'outputs',fullfile(root,'results','jgst_phase1'));
end
