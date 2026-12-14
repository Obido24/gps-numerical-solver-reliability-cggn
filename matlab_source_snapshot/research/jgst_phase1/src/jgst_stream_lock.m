function cleanup=jgst_stream_lock(folder)
% OS-managed exclusive writer lock; released if the MATLAB process exits.
% Lock file remains as infrastructure, not scientific evidence. No deletion.
file=java.io.RandomAccessFile(fullfile(folder,'stream_writer.lock'),'rw');channel=file.getChannel();
try,lock=channel.tryLock();catch ME,channel.close();file.close();error('JGST:StreamLocked','Cannot acquire writer lock: %s',ME.message);end
if isempty(lock),channel.close();file.close();error('JGST:StreamLocked','Another process holds the writer lock.');end
cleanup=onCleanup(@()release(lock,channel,file));
end
function release(lock,channel,file)
try,lock.release();catch ME,warning('JGST:StreamLockRelease','%s',ME.message);end
try,channel.close();file.close();catch ME,warning('JGST:StreamLockClose','%s',ME.message);end
end
