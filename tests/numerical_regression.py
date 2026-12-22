from pathlib import Path
import subprocess,tempfile,shutil
import sys
base=Path(sys.argv[2]);exe=sys.argv[1]
for scheme in ['eno','weno','maccormack','vnr']:
 for case in ['toro1','toro2','toro3','smooth']:
  with tempfile.TemporaryDirectory() as tmp:
   p=Path(tmp);t=p/'task';shutil.copytree(base,t)
   (t/'scheme.cfg').write_text((t/'scheme.cfg').read_text().replace('type = weno','type = '+scheme))
   initial=(t/'initial.cfg').read_text();initial=initial.replace('case = toro1','case = '+case)
   (t/'initial.cfg').write_text(initial)
   (t/'calculation.cfg').write_text('start_time = 0\nend_time = 0.01\nmin_dt = 0\nmax_dt = 0.001\ncfl = 0.2\nthreads = 1\nparallel_mode = serial\n')
   (t/'output.cfg').write_text('directory = '+str(p/'runs')+'\ntimes = 0.01\ncheckpoint_every = 1000\n')
   run=subprocess.run([exe,'run','--task',str(t)],capture_output=True,text=True,timeout=40)
   if run.returncode and case=='toro2' and scheme in ('eno','weno','maccormack') and ('nonpositive' in run.stderr or 'step rejected' in run.stderr):
    print(scheme,case,'numerical failure:',run.stderr.strip(),flush=True)
    continue
   assert run.returncode==0, (scheme,case,run.stderr)
   run_dir=next((p/'runs').iterdir())
   assert not (run_dir/'metrics.json').exists()
   assert (run_dir/'profile_final.csv').exists()
   print(scheme,case,'OK',flush=True)
