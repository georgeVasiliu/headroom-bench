import sys, json
sys.path.insert(0,'/work')
from growmod import run
seed=int(sys.argv[1]); tl=float(sys.argv[2]); kw=json.loads(sys.argv[3]); out=sys.argv[4]
print(sys.argv[3], run(seed,tl,out,**kw))
