function equal=jgst_phase1b_summary_equal(T,U)
% Compare scientific schema/data, not irrelevant table import properties.
equal=height(T)==height(U)&&isequal(T.Properties.VariableNames,U.Properties.VariableNames);
if ~equal,return,end
for j=1:width(T)
 key=T.Properties.VariableNames{j};
 if ~isequaln(T.(key),U.(key)),equal=false;return,end
end
end
