import sys, importlib
from .base import log
task=sys.argv[1] if len(sys.argv)>1 else 'demo'
if task not in 'archive ingest demo benchmark grid gallery'.split():
    raise SystemExit('archive | ingest | demo | benchmark | grid | gallery')
log('start',task=task)
importlib.import_module('.'+task,__package__).main()
log('complete',task=task)
