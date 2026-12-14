function jgst_atomic_save(file,payload,interruptBeforePromotion)
% Save pending MAT fully before same-directory promotion. Fault is test-only.
if nargin<3,interruptBeforePromotion=false;end
tmp=[file '.pending.mat'];save(tmp,'-struct','payload','-v7');
if interruptBeforePromotion,error('JGST:InjectedMATInterruption','Test-only interruption before MAT promotion.');end
[ok,message]=movefile(tmp,file,'f');if ~ok,error('JGST:MATPromotion','Cannot promote MAT: %s',message);end
end
