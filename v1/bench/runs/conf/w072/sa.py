import sys, os, subprocess, shutil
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
static int cnt[560][27];
static int tid[K][K][K];
static int e_t[K][105], e_w[K][105], e_j[K][105], e_wj[K][105], e_l[K][105], e_wl[K][105];
static unsigned long long s[2];
static inline unsigned long long rng(void){unsigned long long s1=s[0],s0=s[1];s[0]=s0;s1^=s1<<23;s[1]=s1^s0^(s1>>17)^(s0>>26);return s[1]+s0;}
static inline double urand(void){return (rng()>>11)*(1.0/9007199254740992.0);}
int main(int argc,char**argv){
  double secs=atof(argv[1]); unsigned long long seed=atoll(argv[2]); double T0=atof(argv[3]),T1=atof(argv[4]);
  const char*out=argv[5]; const char*in=argc>6?argv[6]:NULL;
  s[0]=seed*0x9E3779B97F4A7C15ULL+1; s[1]=seed^0xDEADBEEFCAFEBABEULL; for(int i=0;i<20;i++)rng();
  int t=0; for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)for(int l=j+1;l<K;l++){tid[i][j][l]=t++;}
  for(int c=0;c<K;c++){int n=0;
    for(int j=0;j<K;j++)for(int l=j+1;l<K;l++){ if(j==c||l==c)continue;
      int a[3]={c,j,l};
      for(int x=0;x<3;x++)for(int y=x+1;y<3;y++)if(a[x]>a[y]){int q=a[x];a[x]=a[y];a[y]=q;}
      int w[3]={9,3,1}; int wc=0,wj=0,wl=0;
      for(int x=0;x<3;x++){if(a[x]==c)wc=w[x]; if(a[x]==j)wj=w[x]; if(a[x]==l)wl=w[x];}
      e_t[c][n]=tid[a[0]][a[1]][a[2]]; e_w[c][n]=wc; e_j[c][n]=j; e_wj[c][n]=wj; e_l[c][n]=l; e_wl[c][n]=wl; n++; }
  }
  int ok=0;
  if(in){FILE*f=fopen(in,"r"); if(f){ok=1;for(int r=0;r<R;r++)for(int c=0;c<K;c++)if(fscanf(f,"%d",&M[r][c])!=1)ok=0;fclose(f);}}
  if(!ok) for(int r=0;r<R;r++)for(int c=0;c<K;c++)M[r][c]=rng()%3;
  int score=0;
  for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)for(int l=j+1;l<K;l++){int id=tid[i][j][l];
    for(int r=0;r<R;r++){int code=9*M[r][i]+3*M[r][j]+M[r][l]; if(cnt[id][code]++==0)score++;}}
  int best=score; memcpy(B,M,sizeof M);
  clock_t st=clock(); double T=T0; long long it=0; double frac=0;
  for(;;){
    if((it&0xFFFF)==0){frac=(double)(clock()-st)/CLOCKS_PER_SEC/secs; if(frac>=1)break; T=T0*pow(T1/T0,frac);}
    it++;
    int r=rng()%R,c=rng()%K; int o=M[r][c]; int nv=(o+1+(rng()&1))%3; int dv=nv-o;
    int d=0; int *row=M[r];
    for(int n=0;n<105;n++){
      int base=e_wj[c][n]*row[e_j[c][n]]+e_wl[c][n]*row[e_l[c][n]];
      int *ct=cnt[e_t[c][n]]; int w=e_w[c][n];
      d+=(ct[base+w*nv]==0)-(ct[base+w*o]==1);
    }
    if(d>=0||urand()<exp(d/T)){
      for(int n=0;n<105;n++){
        int base=e_wj[c][n]*row[e_j[c][n]]+e_wl[c][n]*row[e_l[c][n]];
        int *ct=cnt[e_t[c][n]]; int w=e_w[c][n];
        ct[base+w*nv]++; ct[base+w*o]--;
      }
      row[c]=nv; score+=d; (void)dv;
      if(score>best){best=score; memcpy(B,M,sizeof M);}
    }
  }
  FILE*f=fopen(out,"w"); for(int r=0;r<R;r++){for(int c=0;c<K;c++)fprintf(f,"%d%s",B[r][c],c==K-1?"\n":" ");} fclose(f);
  printf("best %d final %d iters %lld\n",best,score,it);
  return 0;
}
'''
def main():
    secs, seed, T0, T1 = sys.argv[1:5]
    inp = sys.argv[5] if len(sys.argv) > 5 else None
    exe = os.path.join(D, 'sa_bin')
    if not os.path.exists(exe):
        if not shutil.which('gcc'):
            print('NO GCC'); return
        open(os.path.join(D, 'sa.c'), 'w').write(C)
        r = subprocess.run(['gcc', '-O2', '-o', exe, os.path.join(D, 'sa.c'), '-lm'], capture_output=True, text=True)
        print('compile', r.returncode, r.stderr[:2000])
        if r.returncode: return
    out = os.path.join(D, 'cand_%s.txt' % seed)
    cmd = [exe, secs, seed, T0, T1, out] + ([os.path.join(D, inp)] if inp else [])
    r = subprocess.run(cmd, capture_output=True, text=True)
    print(r.stdout, r.stderr[:500])
    b = int(r.stdout.split()[1])
    bf = os.path.join(D, 'best_score.txt')
    cur = int(open(bf).read()) if os.path.exists(bf) else 0
    if b > cur:
        shutil.copy(out, os.path.join(D, 'solution.txt'))
        open(bf, 'w').write(str(b))
        print('saved', b)
main()
