#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 178
static int ap[3*N]; static int *a = ap+N;
static int C[N];
static unsigned long long rs;
static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>11); }
static int energy(void){ int E=0; for(int k=1;k<N;k++){int c=0; for(int i=0;i+k<N;i++) c+=a[i]*a[i+k]; C[k]=c; E+=c*c;} return E; }
static int chi(int x,int p){ x%=p; if(x==0) return 1; int r=1,e=(p-1)/2; long long b=x; while(e){ if(e&1) r=(int)((r*b)%p); b=(b*b)%p; e>>=1;} return r==1?1:-1; }
static int fileE=1<<30; static int fbest[N];
static const char *outf;
static void loadfile(void){ FILE*f=fopen(outf,"r"); if(!f) return; int n=0,ch; int t[N]; while((ch=fgetc(f))!=EOF && n<N){ if(ch=='+') t[n++]=1; else if(ch=='-') t[n++]=-1; } fclose(f); if(n==N){ int sv[N]; memcpy(sv,a,sizeof sv); memcpy(a,t,sizeof t); fileE=energy(); memcpy(fbest,t,sizeof t); memcpy(a,sv,sizeof sv);} }
static void save(int *s,int E){ if(E>=fileE) return; fileE=E; memcpy(fbest,s,sizeof(int)*N); char tmp[600]; snprintf(tmp,600,"%s.tmp",outf); FILE*f=fopen(tmp,"w"); for(int i=0;i<N;i++) fputc(s[i]>0?'+':'-',f); fputc('\n',f); fclose(f); rename(tmp,outf); }
int main(int argc,char**argv){
  if(argc<9){ fprintf(stderr,"args\n"); return 1; }
  rs=strtoull(argv[1],0,10)*2654435761ULL+88172645463325252ULL; double secs=atof(argv[2]); int mode=atoi(argv[3]); int L=atoi(argv[4]);
  int tmin=atoi(argv[5]), tex=atoi(argv[6]); int pert=atoi(argv[7]); outf=argv[8];
  memset(ap,0,sizeof ap); loadfile();
  int runbest=1<<30; int rb[N]; int cur0[N]; int cur0E=1<<30; /* ILS incumbent */
  if(mode==2){ memcpy(cur0,fbest,sizeof cur0); cur0E=fileE; }
  int ps[8]={167,163,173,179,181,157,191,193}; int sbest=1<<30; long long nimp=0; int p0=argc>9?atoi(argv[9]):0, np=argc>10?atoi(argv[10]):5; int pi=0, rot=0; int tot=0; for(int q=0;q<np;q++) tot+=ps[p0+q]; long long iters=0, restarts=0;
  clock_t t0=clock(); int tabu[N];
  while((double)(clock()-t0)/CLOCKS_PER_SEC<secs){
    if(mode==0){ for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1; }
    else if(mode==1){ int p=ps[p0+pi]; for(int i=0;i<N;i++) a[i]=chi(i+rot,p); rot++; if(rot>=p){rot=0; pi=(pi+1)%np;} if(restarts>=tot){ for(int q=0;q<pert;q++){int j=rnd()%N; a[j]=-a[j];} } }
    else { memcpy(a,cur0,sizeof cur0); for(int q=0;q<pert;q++){int j=rnd()%N; a[j]=-a[j];} }
    restarts++;
    int E=energy(); int E0=E; if(E<sbest) sbest=E; int wbest=E; int wb[N]; memcpy(wb,a,sizeof wb);
    for(int i=0;i<N;i++) tabu[i]=0;
    for(int it=1; it<=L; it++){
      int bj=-1,bE=1<<30,cnt=0;
      for(int j=0;j<N;j++){
        int aj2=2*a[j]; int s=0; int *u=a+j;
        for(int k=1;k<N;k++){ int d=C[k]-aj2*(u[k]+u[-k]); s+=d*d; }
        if(tabu[j]>it && s>=wbest) continue;
        if(s<bE){bE=s;bj=j;cnt=1;} else if(s==bE){ cnt++; if(rnd()%cnt==0) bj=j; }
      }
      if(bj<0) continue;
      int aj2=2*a[bj]; int *u=a+bj; for(int k=1;k<N;k++) C[k]-=aj2*(u[k]+u[-k]);
      a[bj]=-a[bj]; E=bE; tabu[bj]=it+tmin+(tex>0?rnd()%tex:0);
      if(E<wbest){ wbest=E; memcpy(wb,a,sizeof wb); }
      iters++;
    }
    if(wbest<E0) nimp++; if(wbest<runbest){ runbest=wbest; memcpy(rb,wb,sizeof rb); save(wb,wbest); }
    if(mode==2 && wbest<=cur0E){ cur0E=wbest; memcpy(cur0,wb,sizeof wb); }
  }
  printf("sbest=%d nimp=%lld mode=%d L=%d runbest=%d fileE=%d restarts=%lld iters=%lld cpu=%.1f\n",sbest,nimp,mode,L,runbest,fileE,restarts,iters,(double)(clock()-t0)/CLOCKS_PER_SEC);
  return 0;
}
