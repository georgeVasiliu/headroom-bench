#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#ifndef N
#define N 20
#endif
static int L[N][N], pos[N][N], C[N][N];
static long long total;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int pc(int a,int b){int cnt=0;for(int x=0;x<N;x++){int y=L[b][pos[a][x]];if(y!=x&&L[b][pos[a][y]]==x)cnt++;}return cnt/2;}
static inline int half2(int rp,int*p,int x,int y){int f=0;int im=L[rp][p[x]];if(im!=x&&L[rp][p[im]]==x)f++;im=L[rp][p[y]];if(im!=y&&L[rp][p[im]]==y)f++;}
static void readfile(const char*fn){FILE*f=fopen(fn,"r");for(int i=0;i<N;i++)for(int j=0;j<N;j++)if(fscanf(f,"%d",&L[i][j])!=1){fprintf(stderr,"read err\n");exit(1);}fclose(f);}
static void writefile(const char*fn){FILE*f=fopen(fn,"w");for(int i=0;i<N;i++){for(int j=0;j<N;j++)fprintf(f,"%d%s",L[i][j],j==N-1?"":" ");fprintf(f,"\n");}fclose(f);}
static void init(void){
  for(int r=0;r<N;r++)for(int c=0;c<N;c++)pos[r][L[r][c]]=c;
  total=0;
  for(int a=0;a<N;a++)for(int b=0;b<N;b++)C[a][b]=0;
  for(int a=0;a<N;a++)for(int b=a+1;b<N;b++){C[a][b]=C[b][a]=pc(a,b);total+=C[a][b];}
}
int main(int argc,char**argv){
  const char*in=argv[1]; const char*out=argv[2];
  double tlimit=atof(argv[3]); double T0=atof(argv[4]); double T1=atof(argv[5]);
  if(argc>6) rs=strtoull(argv[6],0,10);
  readfile(in); init();
  long long best=total;
  fprintf(stderr,"start total=%lld\n",total);
  writefile(out);
  struct timespec st; clock_gettime(CLOCK_MONOTONIC,&st);
  double t0=st.tv_sec+st.tv_nsec*1e-9;
  long long iters=0, acc=0;
  int dlt[N];
  double T=T0;
  for(;;){
    if((iters&1023)==0){
      clock_gettime(CLOCK_MONOTONIC,&st);
      double t=st.tv_sec+st.tv_nsec*1e-9-t0;
      if(t>tlimit)break;
      T=T0*pow(T1/T0,t/tlimit);
    }
    iters++;
    int mv=rnd()&1;
    if(mv==0){
      int r=rnd()%N; int c1=rnd()%N,c2=rnd()%N; if(c1==c2)continue;
      int x=L[r][c1],y=L[r][c2];
      int sum=0;
      for(int rp=0;rp<N;rp++){
        if(rp==r){dlt[rp]=0;continue;}
        int fold=half2(rp,pos[r],x,y);
        int a=pos[r][x],b=pos[r][y]; pos[r][x]=b; pos[r][y]=a;
        int fnew=half2(rp,pos[r],x,y);
        pos[r][x]=a; pos[r][y]=b;
        dlt[rp]=fnew-fold; sum+=dlt[rp];
      }
      if(sum&1){fprintf(stderr,"BUG odd delta\n");exit(3);}
      int delta=sum/2;
      if(delta>=0 || (double)(rnd()%1000000)/1000000.0 < exp(delta/T)){
        L[r][c1]=y;L[r][c2]=x; pos[r][x]=c2; pos[r][y]=c1;
        for(int rp=0;rp<N;rp++) if(rp!=r){C[r][rp]+=dlt[rp]/2;C[rp][r]=C[r][rp];}
        total+=delta; acc++;
        if(total>best){best=total;writefile(out);}
      }
    } else {
      int c=rnd()%N; int r1=rnd()%N,r2=rnd()%N; if(r1==r2)continue;
      // swap entries in column c between rows r1,r2
      int x=L[r1][c],y=L[r2][c];
      int oldsum=0,newsum=0;
      L[r1][c]=y;L[r2][c]=x;
      for(int s=0;s<N;s++)pos[r1][L[r1][s]]=s;
      for(int s=0;s<N;s++)pos[r2][L[r2][s]]=s;
      for(int rp=0;rp<N;rp++){
        if(rp==r1||rp==r2)continue;
        int a1=C[r1][rp], a2=C[r2][rp];
        int b1=pc(r1,rp), b2=pc(r2,rp);
        newsum+=b1+b2; oldsum+=a1+a2;
      }
      int a12=C[r1][r2], b12=pc(r1,r2);
      newsum+=b12; oldsum+=a12;
      int delta=newsum-oldsum;
      if(delta>=0 || (double)(rnd()%1000000)/1000000.0 < exp(delta/T)){
        // keep swap, update C
        for(int rp=0;rp<N;rp++){if(rp==r1||rp==r2)continue; C[r1][rp]=C[rp][r1]=pc(r1,rp); C[r2][rp]=C[rp][r2]=pc(r2,rp);}
        C[r1][r2]=C[r2][r1]=pc(r1,r2);
        total+=delta; acc++;
        if(total>best){best=total;writefile(out);}
      } else {
        // revert
        L[r1][c]=x;L[r2][c]=y;
        for(int s=0;s<N;s++)pos[r1][L[r1][s]]=s;
        for(int s=0;s<N;s++)pos[r2][L[r2][s]]=s;
      }
    }
  }
  fprintf(stderr,"iters=%lld acc=%lld best=%lld\n",iters,acc,best);
  return 0;
}
