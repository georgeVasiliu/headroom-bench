import sys, os, subprocess
D = os.path.dirname(os.path.abspath(__file__))
C = r'''
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include <string.h>
#define R 31
#define K 16
static int M[R][K], B[R][K];
static int tid[K][K][K];
static int cnt[560][27];
static int ej[K][105], el[K][105], et[K][105], ewc[K][105], ewj[K][105], ewl[K][105];
static unsigned long long s[2];
static inline unsigned long long rnd(void){unsigned long long s1=s[0],s0=s[1];s[0]=s0;s1^=s1<<23;s[1]=s1^s0^(s1>>17)^(s0>>26);return s[1]+s0;}
static inline double urnd(void){return (rnd()>>11)*(1.0/9007199254740992.0);}
int main(int argc,char**argv){
  double secs=atof(argv[1]); unsigned long long seed=atoll(argv[2]); double T0=atof(argv[3]),T1=atof(argv[4]);
  const char*out=argv[5]; const char*in=argc>6?argv[6]:NULL;
  s[0]=seed*0x9E3779B97F4A7C15ULL+1; s[1]=seed^0xD1B54A32D192ED03ULL; for(int i=0;i<50;i++)rnd();
  int t=0; for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)for(int l=j+1;l<K;l++){tid[i][j][l]=t++;}
  for(int c=0;c<K;c++){int n=0;for(int j=0;j<K;j++)if(j!=c)for(int l=j+1;l<K;l++)if(l!=c){
    int a[3]={c,j,l};int w[3];
    /* sort */
    int idx[3]={0,1,2};
    for(int x=0;x<3;x++)for(int y=x+1;y<3;y++)if(a[idx[x]]>a[idx[y]]){int q=idx[x];idx[x]=idx[y];idx[y]=q;}
    int ww[3]={9,3,1}; for(int x=0;x<3;x++)w[idx[x]]=ww[x];
    et[c][n]=tid[a[idx[0]]][a[idx[1]]][a[idx[2]]]; ej[c][n]=j; el[c][n]=l; ewc[c][n]=w[0]; ewj[c][n]=w[1]; ewl[c][n]=w[2]; n++;}}
  for(int r=0;r<R;r++)for(int c=0;c<K;c++)M[r][c]=rnd()%3;
  if(in){FILE*f=fopen(in,"r");if(f){for(int r=0;r<R;r++)for(int c=0;c<K;c++)if(fscanf(f,"%d",&M[r][c])!=1)M[r][c]=0;fclose(f);}}
  int score=0; memset(cnt,0,sizeof cnt);
  for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)for(int l=j+1;l<K;l++)for(int r=0;r<R;r++){int*p=&cnt[tid[i][j][l]][9*M[r][i]+3*M[r][j]+M[r][l]];if(*p==0)score++;(*p)++;}
  int best=score; memcpy(B,M,sizeof M);
  double T=T0; double ex[64]; for(int d=0;d<64;d++)ex[d]=exp(-d/T);
  clock_t st=clock(); unsigned long long it=0; int oc[105],nc[105];
  for(;;){
    if((it&8191)==0){double el_=(double)(clock()-st)/CLOCKS_PER_SEC; if(el_>=secs)break; T=T0*pow(T1/T0,el_/secs); for(int d=0;d<64;d++)ex[d]=exp(-d/T);}
    it++;
    unsigned long long x=rnd(); int r=(x>>8)%R, c=(x>>20)%K; int old=M[r][c]; int nv=(old+1+((x>>40)&1))%3;
    int delta=0; int*Mr=M[r];
    for(int n=0;n<105;n++){int base=ewj[c][n]*Mr[ej[c][n]]+ewl[c][n]*Mr[el[c][n]]; int o=base+ewc[c][n]*old, w=base+ewc[c][n]*nv; oc[n]=o;nc[n]=w; int*p=cnt[et[c][n]]; delta+=(p[w]==0)-(p[o]==1);}
    if(delta<0){ if(-delta>=64 || urnd()>=ex[-delta]) continue; }
    for(int n=0;n<105;n++){int*p=cnt[et[c][n]]; p[oc[n]]--; p[nc[n]]++;}
    Mr[c]=nv; score+=delta;
    if(score>best){best=score;memcpy(B,M,sizeof M);}
  }
  FILE*f=fopen(out,"w"); for(int r=0;r<R;r++){for(int c=0;c<K;c++)fprintf(f,"%d%s",B[r][c],c==K-1?"\n":" ");} fclose(f);
  printf("best %d final %d iters %llu\n",best,score,it);
  return 0;
}
'''
exe = os.path.join(D, 'sa_bin')
if not os.path.exists(exe):
    open(os.path.join(D, 'sa.c'), 'w').write(C)
    subprocess.check_call(['gcc', '-O2', '-o', exe, os.path.join(D, 'sa.c'), '-lm'])
secs, seed, T0, T1 = sys.argv[1:5]
out = os.path.join(D, 'cand_%s.txt' % seed)
args = [exe, secs, seed, T0, T1, out]
if len(sys.argv) > 5:
    args.append(os.path.join(D, sys.argv[5]))
res = subprocess.check_output(args).decode()
print(res.strip())
best = int(res.split()[1])
bf = os.path.join(D, 'best_score.txt')
cur = int(open(bf).read()) if os.path.exists(bf) else 0
if best > cur:
    open(os.path.join(D, 'solution.txt'), 'w').write(open(out).read())
    open(bf, 'w').write(str(best))
    print('updated solution', best)
