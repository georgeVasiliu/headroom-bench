import sys, os, subprocess
D = os.path.dirname(os.path.abspath(__file__))
SRC = r'''
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define R 31
#define K 16
static int M[R][K], B[R][K];
static unsigned char cnt[560][27];
static int et[K][105], em[K][105], eo1[K][105], eo2[K][105], ew1[K][105], ew2[K][105];
static unsigned long long s;
static inline unsigned long long rnd(void){ s^=s<<13; s^=s>>7; s^=s<<17; return s; }
static inline int change(int r,int c,int b){
  int a=M[r][c], d=0; int *row=M[r];
  for(int e=0;e<105;e++){
    int t=et[c][e]; int base=ew1[c][e]*row[eo1[c][e]]+ew2[c][e]*row[eo2[c][e]]; int m=em[c][e];
    if(--cnt[t][base+m*a]==0) d--;
    if(cnt[t][base+m*b]++==0) d++;
  }
  row[c]=b; return d;
}
static void save(const char*fn){ FILE*f=fopen(fn,"w"); for(int r=0;r<R;r++){ for(int c=0;c<K;c++) fprintf(f,"%d%s",B[r][c],c==K-1?"\n":" "); } fclose(f); }
int main(int argc,char**argv){
  int mode=atoi(argv[1]); double secs=atof(argv[2]); s=88172645463325252ULL^(unsigned long long)(atoll(argv[3])*2654435761ULL+12345);
  double T0=atof(argv[4]),T1=atof(argv[5]); const char*out=argv[6]; const char*init=argv[7];
  for(int i=0;i<20;i++) rnd();
  int ne[K]; memset(ne,0,sizeof ne); int t=0;
  for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)for(int l=j+1;l<K;l++){
    int c,e;
    c=i;e=ne[c]++;et[c][e]=t;em[c][e]=9;eo1[c][e]=j;ew1[c][e]=3;eo2[c][e]=l;ew2[c][e]=1;
    c=j;e=ne[c]++;et[c][e]=t;em[c][e]=3;eo1[c][e]=i;ew1[c][e]=9;eo2[c][e]=l;ew2[c][e]=1;
    c=l;e=ne[c]++;et[c][e]=t;em[c][e]=1;eo1[c][e]=i;ew1[c][e]=9;eo2[c][e]=j;ew2[c][e]=3;
    t++;
  }
  int ok=0;
  if(strcmp(init,"-")){ FILE*f=fopen(init,"r"); if(f){ ok=1; for(int r=0;r<R;r++)for(int c=0;c<K;c++) if(fscanf(f,"%d",&M[r][c])!=1) ok=0; fclose(f);} }
  if(!ok){ for(int c=0;c<K;c++){ int p[R]; for(int r=0;r<R;r++)p[r]=r; for(int r=R-1;r>0;r--){int j=rnd()%(r+1);int x=p[r];p[r]=p[j];p[j]=x;} int off=rnd()%3; for(int r=0;r<R;r++)M[p[r]][c]=(r+off)%3; } }
  memset(cnt,0,sizeof cnt); int cur=0; t=0;
  for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)for(int l=j+1;l<K;l++){ for(int r=0;r<R;r++){ if(cnt[t][9*M[r][i]+3*M[r][j]+M[r][l]]++==0)cur++; } t++; }
  int best=cur; memcpy(B,M,sizeof M);
  double pt[64]; clock_t st=clock(); double T=T0; unsigned long long it=0; double lastsave=0;
  for(;;){
    if((it&8191)==0){
      double el=(double)(clock()-st)/CLOCKS_PER_SEC; if(el>=secs)break;
      T=T0*pow(T1/T0,el/secs); for(int d=0;d<64;d++)pt[d]=exp(-d/T)*18446744073709551615.0;
      if(el-lastsave>3){ save(out); lastsave=el; }
    }
    it++;
    int c=rnd()%K, d;
    if(mode==0){
      int r=rnd()%R; int a=M[r][c]; int b=(a+1+rnd()%2)%3;
      d=change(r,c,b);
      if(d<0 && (d<=-64 || (double)rnd()>pt[-d])){ change(r,c,a); continue; }
    } else {
      int r1=rnd()%R, r2=rnd()%R; int a=M[r1][c], b=M[r2][c]; if(a==b)continue;
      d=change(r1,c,b)+change(r2,c,a);
      if(d<0 && (d<=-64 || (double)rnd()>pt[-d])){ change(r1,c,a); change(r2,c,b); continue; }
    }
    cur+=d;
    if(cur>best){ best=cur; memcpy(B,M,sizeof M); }
  }
  save(out); printf("mode %d secs %.1f T %.3f-%.3f iters %llu best %d final %d\n",mode,secs,T0,T1,it,best,cur);
  return 0;
}
'''
def score(path):
    M = [list(map(int, l.split())) for l in open(path) if l.split()]
    if len(M) != 31 or any(len(r) != 16 for r in M): return -1
    cols = list(zip(*M)); tot = 0
    for i in range(16):
        for j in range(i+1, 16):
            p = [9*a+3*b for a, b in zip(cols[i], cols[j])]
            for l in range(j+1, 16):
                tot += len(set(x+y for x, y in zip(p, cols[l])))
    return tot
exe = os.path.join(D, 'sa_bin')
if not os.path.exists(exe):
    open(os.path.join(D, 'sa.c'), 'w').write(SRC)
    r = subprocess.run(['gcc', '-O2', '-o', exe, os.path.join(D, 'sa.c'), '-lm'], capture_output=True, text=True)
    print('compile', r.returncode, r.stderr[:500])
    if r.returncode: sys.exit(1)
sol = os.path.join(D, 'solution.txt')
best = score(sol)
for n, cfg in enumerate(sys.argv[1:]):
    mode, secs, seed, T0, T1, init = cfg.split(':')
    out = os.path.join(D, 'cand_%s_%s.txt' % (mode, seed))
    if init != '-': init = os.path.join(D, init)
    r = subprocess.run([exe, mode, secs, seed, T0, T1, out, init], capture_output=True, text=True)
    sc = score(out)
    print(cfg, '|', r.stdout.strip(), r.stderr[:200], '| score', sc, flush=True)
    if sc > best:
        best = sc
        open(sol, 'w').write(open(out).read())
        print('  saved', best, flush=True)
