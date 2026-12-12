#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define N 178
static int a[N+1],p[3*N+4],C[N],P[2*N+4];
static int d[N+1];
static long long E;
static unsigned rs=12345u;
static inline unsigned rnd(void){rs^=rs<<13;rs^=rs>>17;rs^=rs<<5;return rs;}
static inline int av(int i){return p[N+i];}
static void fullinit(void){
  for(int i=1;i<=N;i++)p[N+i]=a[i];
  E=0;
  for(int k=1;k<N;k++){int c=0;for(int i=1;i+k<=N;i++)c+=a[i]*a[i+k];C[k]=c;E+=(long long)c*c;}
  for(int s=0;s<=2*N+3;s++){int q=0;for(int m=1;m<=N;m++)q+=av(m)*av(s-m);P[s]=q;}
  for(int i=1;i<=N;i++){const int*pp=p+N+i;int ai=a[i],s=0;
    for(int k=1;k<N;k++){int t=pp[k]+pp[-k];int dc=-2*ai*t;s+=2*C[k]*dc+dc*dc;} d[i]=s;}
}
static int dC[N];
static inline void step(int q){
  E += d[q];
  int aq=a[q];
  const int*pp=p+N+q;
  for(int k=1;k<N;k++) dC[k]=-2*aq*(pp[k]+pp[-k]);
  for(int i=1;i<=N;i++){ if(i==q) continue;
    int dd=q-i; if(dd<0)dd=-dd;
    int w=a[i]*aq;
    d[i] += 16*w*C[dd] + 8*w*P[q+i] - 16 + 8*w*dC[dd] - 16*aq*av(2*i-q);
  }
  for(int k=1;k<N;k++) C[k]+=dC[k];
  { int twoq=2*q;
    for(int s=0;s<=2*N;s++){ if(s==twoq) continue; P[s]+= -4*aq*av(s-q); } }
  a[q]=-aq; p[N+q]=-aq;
  { const int*pq=p+N+q; int aq2=-aq; int s=0;
    for(int k=1;k<N;k++){int t=pq[k]+pq[-k];int dc=-2*aq2*t;s+=2*C[k]*dc+dc*dc;}
    d[q]=s; }
}
static long long gbestE; static int gbest[N+1]; static const char*outf;
static void save(void){FILE*f=fopen(outf,"w");for(int i=1;i<=N;i++)fputc(gbest[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
int main(int argc,char**argv){
  double tlim=atof(argv[1]); rs=(unsigned)strtoul(argv[2],0,10);
  int tmin=atoi(argv[3]),tmax=atoi(argv[4]); long long stag=atoll(argv[5]);
  int chk=atoi(argv[6]); outf=argv[7];
  clock_t t0=clock();
  gbestE=(long long)1<<62;
  static int tabu[N+2];
  { FILE*sf=fopen(argv[8],"r"); if(sf){ char buf[4096]; size_t got=fread(buf,1,4095,sf); fclose(sf); buf[got]=0;
      int j=0; for(size_t z=0;z<got && j<N;z++){ if(buf[z]=='+'){a[++j]=1;} else if(buf[z]=='-'){a[++j]=-1;} }
      if(j<N){ for(int i=1;i<=N;i++)a[i]=(rnd()&1)?1:-1; } }
    else { for(int i=1;i<=N;i++)a[i]=(rnd()&1)?1:-1; } }
  fullinit();
  gbestE=E; for(int i=1;i<=N;i++)gbest[i]=a[i];
  long long curE=E, locBest=E, lastImp=0; memset(tabu,0,sizeof tabu);
  for(int i=1;i<=N;i++) if(d[i]<0){} /* noop */
  long long moves=0;
  for(long long it=1;;it++){
    if((it&8191)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tlim) break;
    int bi=-1,bv=1<<30;
    for(int i=1;i<=N;i++){
      int dv=d[i];
      if(tabu[i]>it && curE+dv>=locBest) continue;
      if(dv<bv){bv=dv;bi=i;}
    }
    if(bi<0) bi=1+(int)(rnd()%N);
    step(bi); curE=E; moves++;
    tabu[bi]=(int)(it+tmin+(int)(rnd()%(unsigned)(tmax-tmin+1)));
    if(chk && (moves%chk)==0){ /* validate */
      long long E2=0; for(int k=1;k<N;k++){int c=0;for(int i=1;i+k<=N;i++)c+=a[i]*a[i+k]; if(c!=C[k]){printf("BAD C %d\n",k);return 1;} E2+=(long long)c*c;}
      if(E2!=E){printf("BAD E %lld %lld\n",E2,E);return 1;}
      for(int i=1;i<=N;i++){int s=0;const int*pp=p+N+i;for(int k=1;k<N;k++){int t=pp[k]+pp[-k];int dc=-2*a[i]*t;s+=2*C[k]*dc+dc*dc;} if(s!=d[i]){printf("BAD d %d %d %d\n",i,s,d[i]);return 1;}}
      for(int s=0;s<=2*N;s++){int q=0;for(int m=1;m<=N;m++)q+=av(m)*av(s-m); if(q!=P[s]){printf("BAD P %d\n",s);return 1;}}
    }
    if(curE<locBest){locBest=curE;lastImp=it;}
    if(curE<gbestE){gbestE=curE;for(int i=1;i<=N;i++)gbest[i]=a[i];save();
      fprintf(stderr,"t=%.2f mv=%lld E=%lld F=%.3f\n",(double)(clock()-t0)/CLOCKS_PER_SEC,moves,gbestE,31684.0/(2.0*gbestE));}
    if(it-lastImp>stag){
      /* restart from best with perturbation */
      for(int i=1;i<=N;i++)a[i]=gbest[i];
      int nf=2+(int)(rnd()%6);
      for(int z=0;z<nf;z++){int i=1+(int)(rnd()%N);a[i]=-a[i];}
      fullinit(); curE=E; locBest=E; lastImp=it; memset(tabu,0,sizeof tabu);
    }
  }
  printf("E=%lld F=%.3f moves=%lld\n",gbestE,31684.0/(2.0*gbestE),moves);
  return 0;
}
