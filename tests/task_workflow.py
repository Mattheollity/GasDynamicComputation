import pathlib, subprocess, sys, tempfile, zipfile
exe, template = sys.argv[1:]
with tempfile.TemporaryDirectory() as tmp:
    base = pathlib.Path(tmp)
    task = base/'task'; task.mkdir()
    for source in pathlib.Path(template).glob('*.cfg'):
        (task/source.name).write_bytes(source.read_bytes())
    (task/'output.cfg').write_text(f'directory = {base / "runs"}\ntimes = 0.005, 0.01\ncheckpoint_every = 1\n')
    subprocess.run([exe,'run','--task',str(task)],check=True,capture_output=True,text=True)
    runs = list((base/'runs').iterdir())
    assert len(runs)==1, runs
    run = runs[0]
    assert (run/'parameters_initial.zip').is_file()
    assert not (run/'metrics.json').exists()
    with zipfile.ZipFile(run/'parameters_initial.zip') as archive:
        assert 'physics.cfg' in archive.namelist()
        assert 'effective_config.json' in archive.namelist()
    assert (run/'checkpoints/step_3.dat').is_file()
    original=(run/'profile_final.csv').read_bytes()
    subprocess.run([exe,'resume','--task',str(task),'--run',str(run),'--step','3'],check=True,capture_output=True,text=True)
    assert (run/'parameters_resume_step_3.zip').is_file()
    assert (run/'profile_final.csv').read_bytes()==original
    continuations=list((run/'continuations').iterdir())
    assert len(continuations)==1
    assert (continuations[0]/'profile_final.csv').is_file()
    assert (continuations[0]/'checkpoints/step_7.dat').is_file()
