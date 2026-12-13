#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define MX 20
static int n;
static int L[MX][MX], pos[MX][MX], colpos[MX][MX];
static int total;
static unsigned st;
static inline unsigned rnd(){ st^=st<<13; st^=st>>17; st^=st<<5; return st; }

static int cntrow(int r1,int r2){
    int nx[MX],c,cnt=0;
    for(c=0;c<n;c++) nx[c]=pos[L[r1][c]][r2];
    for(c=0;c<n;c++){int y=nx[c]; if(y>c&&nx[y]==c)cnt++;}
    return cnt;
}
static int cntsym(int s,int u){
    int nx[MX],r,cnt=0;
    for(r=0;r<n;r++) nx[r]=colpos[s][pos[u][r]];
    for(r=0;r<n;r++){int y=nx[r]; if(y>r&&nx[y]==r)cnt++;}
    return cnt;
}
static int fullscore(){int r1,r2,t=0;for(r1=0;r1<n;r1++)for(r2=r1+1;r2<n;r2++)t+=cntrow(r1,r2);return t;}
static void rebuild(){int r,c,s;for(s=0;s<n;s++)for(r=0;r<n;r++)pos[s][r]=-1;
  for(r=0;r<n;r++)for(c=0;c<n;c++){int v=L[r][c];pos[v][r]=c;colpos[v][c]=r;}}
/* save best */
static int best; static int BL[MX][MX]; static const char*outp;
static void savebest(){best=total;memcpy(BL,L,sizeof L);FILE*g=fopen(outp,"w");
  for(int r=0;r<n;r++){for(int c=0;c<n;c++)fprintf(g,c?" %d":"%d",L[r][c]);fprintf(g,"\n");}fclose(g);}

static void applyA(int s,int u,int*rows,int k){
    for(int i=0;i<k;i++){int r=rows[i],cs=pos[s][r],cu=pos[u][r];
        L[r][cs]=u;L[r][cu]=s;pos[s][r]=cu;pos[u][r]=cs;colpos[s][cu]=r;colpos[u][cs]=r;}
}
static void applyB(int r1,int r2,int*cols,int k){
    for(int i=0;i<k;i++){int c=cols[i];int a=L[r1][c],b=L[r2][c];
        L[r1][c]=b;L[r2][c]=a;pos[b][r1]=c;pos[a][r2]=c;colpos[b][c]=r1;colpos[a][c]=r2;}
}
static void applyC(int c1,int c2,int*rows,int k){
    for(int i=0;i<k;i++){int r=rows[i];int a=L[r][c1],b=L[r][c2];
        L[r][c1]=b;L[r][c2]=a;pos[b][r]=c1;pos[a][r]=c2;colpos[b][c1]=r;colpos[a][c2]=r;}
}
int main(int argc,char**argv){
    st=(unsigned)atoi(argv[1]); long iters=atol(argv[2]); double T0=atof(argv[3]),T1=atof(argv[4]);
    const char*inp=argv[5]; outp=argv[6]; int domode=atoi(argv[7]); /*0=all,1=A only,2=B,3=C*/
    FILE*f=fopen(inp,"r");
    { int flat[MX*MX],cnt=0,v; while(fscanf(f,"%d",&v)==1 && cnt<MX*MX) flat[cnt++]=v;
      n=(int)(sqrt((double)cnt)+0.5); if(n*n!=cnt){fprintf(stderr,"bad n %d\n",cnt);return 1;}
      for(int r=0;r<n;r++)for(int c=0;c<n;c++)L[r][c]=flat[r*n+c]; }
    fclose(f);
    rebuild(); total=fullscore(); best=total; memcpy(BL,L,sizeof L);
    fprintf(stderr,"n=%d start=%d\n",n,total);
    int affrow[MX*MX],affsym[2*MX];
    for(long it=0;it<iters;it++){
        double frac=(double)it/(double)iters;
        double T=T0*pow(T1/T0,frac);
        int mode = domode?domode:(1+rnd()%4);
        int na=0; int oldc[MX*MX]; int delta=0;
        if(mode==1){ /* symbol trade */
            int s=rnd()%n,u=rnd()%n; if(s==u)u=(u+1)%n;
            int nx[MX],vis[MX],cs_[MX],nc=0,r;
            for(r=0;r<n;r++) nx[r]=colpos[s][pos[u][r]];
            memset(vis,0,sizeof(int)*n);
            for(r=0;r<n;r++) if(!vis[r]){cs_[nc++]=r;int x=r;while(!vis[x]){vis[x]=1;x=nx[x];}}
            int pk=rnd()%nc, rows[MX],k=0,x=cs_[pk];
            do{rows[k++]=x;x=nx[x];}while(x!=cs_[pk]);
            na=0;
            for(int v=0;v<n;v++){if(v!=u){int a=s,b=v;if(a>b){int t=a;a=b;b=t;}affsym[na++]=a*n+b;}
                                 if(v!=s){int a=u,b=v;if(a>b){int t=a;a=b;b=t;}affsym[na++]=a*n+b;}}
            for(int i=0;i<na;i++)oldc[i]=cntsym(affsym[i]/n,affsym[i]%n);
            applyA(s,u,rows,k);
            for(int i=0;i<na;i++)delta+=cntsym(affsym[i]/n,affsym[i]%n)-oldc[i];
            int acc; if(delta>=0)acc=1; else { double q=(double)delta/T; acc = (q>-18.0)&&((double)(rnd()%1000000)/1e6 < exp(q)); }
            if(acc){total+=delta; if(total>best)savebest();} else applyA(s,u,rows,k);
        } else if(mode==2){ /* row swap on cycle */
            int r1=rnd()%n,r2=rnd()%n; if(r1==r2)r2=(r2+1)%n;
            int nx[MX],vis[MX],cs_[MX],nc=0,c;
            for(c=0;c<n;c++) nx[c]=pos[L[r1][c]][r2];
            memset(vis,0,sizeof(int)*n);
            for(c=0;c<n;c++) if(!vis[c]){cs_[nc++]=c;int x=c;while(!vis[x]){vis[x]=1;x=nx[x];}}
            int pk=rnd()%nc,cols[MX],k=0,x=cs_[pk];
            do{cols[k++]=x;x=nx[x];}while(x!=cs_[pk]);
            na=0;
            for(int v=0;v<n;v++){if(v!=r1){int a=r1,b=v;if(a>b){int t=a;a=b;b=t;}affrow[na++]=a*n+b;}
                                 if(v!=r2){int a=r2,b=v;if(a>b){int t=a;a=b;b=t;}affrow[na++]=a*n+b;}}
            for(int i=0;i<na;i++)oldc[i]=cntrow(affrow[i]/n,affrow[i]%n);
            applyB(r1,r2,cols,k);
            for(int i=0;i<na;i++)delta+=cntrow(affrow[i]/n,affrow[i]%n)-oldc[i];
            int acc; if(delta>=0)acc=1; else { double q=(double)delta/T; acc = (q>-18.0)&&((double)(rnd()%1000000)/1e6 < exp(q)); }
            if(acc){total+=delta; if(total>best)savebest();} else applyB(r1,r2,cols,k);
        } else if(mode==4){ /* 3x3 transpose trade */
            int rr[3],cc[3];
            for(int i=0;i<3;i++){ rr[i]=rnd()%n; for(int j=0;j<i;j++) if(rr[j]==rr[i]) {i=-1;break;} }
            if(rr[0]<0) continue;
            for(int i=0;i<3;i++){ cc[i]=rnd()%n; for(int j=0;j<i;j++) if(cc[j]==cc[i]) {i=-1;break;} }
            if(cc[0]<0) continue;
            int sym[3][3]; int ok=1; int dsym[3]; int nd=0;
            for(int i=0;i<3;i++)for(int j=0;j<3;j++){ sym[i][j]=L[rr[i]][cc[j]]; }
            for(int i=0;i<3;i++)for(int j=0;j<3;j++){ int v=sym[i][j],f=0;
                for(int q=0;q<nd;q++) if(dsym[q]==v) f=1;
                if(!f){ if(nd<3) dsym[nd++]=v; else ok=0; } }
            if(!ok||nd!=3) continue;
            int mark[MX]; memset(mark,0,sizeof mark); for(int i=0;i<3;i++)mark[rr[i]]=1;
            na=0;
            for(int a=0;a<n;a++)for(int b=a+1;b<n;b++) if(mark[a]||mark[b]) affrow[na++]=a*n+b;
            for(int i=0;i<na;i++)oldc[i]=cntrow(affrow[i]/n,affrow[i]%n);
            for(int i=0;i<3;i++)for(int j=0;j<3;j++){ L[rr[i]][cc[j]]=sym[j][i]; }
            for(int i=0;i<3;i++)for(int j=0;j<3;j++){ int v=sym[j][i]; pos[v][rr[i]]=cc[j]; colpos[v][cc[j]]=rr[i]; }
            for(int i=0;i<na;i++)delta+=cntrow(affrow[i]/n,affrow[i]%n)-oldc[i];
            int acc; if(delta>=0)acc=1; else { double q=(double)delta/T; acc = (q>-18.0)&&((double)(rnd()%1000000)/1e6 < exp(q)); }
            if(acc){total+=delta; if(total>best)savebest();}
            else { for(int i=0;i<3;i++)for(int j=0;j<3;j++){ L[rr[i]][cc[j]]=sym[i][j]; }
                   for(int i=0;i<3;i++)for(int j=0;j<3;j++){ int v=sym[i][j]; pos[v][rr[i]]=cc[j]; colpos[v][cc[j]]=rr[i]; } }
        } else { /* column swap on cycle */
            int c1=rnd()%n,c2=rnd()%n; if(c1==c2)c2=(c2+1)%n;
            int nx[MX],vis[MX],cs_[MX],nc=0,r;
            for(r=0;r<n;r++) nx[r]=colpos[L[r][c1]][c2];
            memset(vis,0,sizeof(int)*n);
            for(r=0;r<n;r++) if(!vis[r]){cs_[nc++]=r;int x=r;while(!vis[x]){vis[x]=1;x=nx[x];}}
            int pk=rnd()%nc,rows[MX],k=0,x=cs_[pk];
            do{rows[k++]=x;x=nx[x];}while(x!=cs_[pk]);
            int mark[MX]; memset(mark,0,sizeof mark); for(int i=0;i<k;i++)mark[rows[i]]=1;
            na=0;
            for(int a=0;a<n;a++)for(int b=a+1;b<n;b++) if(mark[a]||mark[b]) affrow[na++]=a*n+b;
            for(int i=0;i<na;i++)oldc[i]=cntrow(affrow[i]/n,affrow[i]%n);
            applyC(c1,c2,rows,k);
            for(int i=0;i<na;i++)delta+=cntrow(affrow[i]/n,affrow[i]%n)-oldc[i];
            int acc; if(delta>=0)acc=1; else { double q=(double)delta/T; acc = (q>-18.0)&&((double)(rnd()%1000000)/1e6 < exp(q)); }
            if(acc){total+=delta; if(total>best)savebest();} else applyC(c1,c2,rows,k);
        }
    }
    fprintf(stderr,"best %d final %d full %d\n",best,total,fullscore());
    printf("%d\n",best);
    return 0;
}
