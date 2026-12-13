#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXC 2300
#define MAXR 22000
#define MAXNODES (MAXR*7+MAXC+10)

int ORN[8][7][2]; int NOR=0;
int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};

void sortpts(int t[7][2]){for(int a=0;a<7;a++)for(int b=a+1;b<7;b++)if(t[b][0]<t[a][0]||(t[b][0]==t[a][0]&&t[b][1]<t[a][1])){int a0=t[a][0],a1=t[a][1];t[a][0]=t[b][0];t[a][1]=t[b][1];t[b][0]=a0;t[b][1]=a1;}}
void normshp(int c[7][2],int out[7][2]){int mx=100,my=100;for(int i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}int t[7][2];for(int i=0;i<7;i++){t[i][0]=c[i][0]-mx;t[i][1]=c[i][1]-my;}sortpts(t);for(int i=0;i<7;i++){out[i][0]=t[i][0];out[i][1]=t[i][1];}}
int same(int a[7][2],int b[7][2]){for(int i=0;i<7;i++)if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1])return 0;return 1;}
void genorients(){
  int cur[7][2],t[7][2],n[7][2];
  for(int i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
  for(int r=0;r<4;r++){
    for(int i=0;i<7;i++){t[i][0]=cur[i][1];t[i][1]=-cur[i][0];}
    for(int i=0;i<7;i++){cur[i][0]=t[i][0];cur[i][1]=t[i][1];}
    for(int m=0;m<2;m++){
      int s[7][2];
      for(int i=0;i<7;i++){s[i][0]=m? -cur[i][0]:cur[i][0]; s[i][1]=cur[i][1];}
      normshp(s,n);
      int dup=0;for(int k=0;k<NOR;k++)if(same(ORN[k],n)){dup=1;break;}
      if(!dup){for(int i=0;i<7;i++){ORN[NOR][i][0]=n[i][0];ORN[NOR][i][1]=n[i][1];}NOR++;}
    }
  }
}

int L[MAXNODES],R[MAXNODES],U[MAXNODES],D[MAXNODES],COL[MAXNODES],ROW[MAXNODES],SZ[MAXC];
int nodes;
int mapidx[4096];
int rid_cells[MAXR][7];
int nrows;
int ncells;
int chosen[MAXR]; int nchosen;
int allowance;
long long nodecount,nodelimit;
clock_t t0; double tlimit;
int abortflag;
int solfound;
int sol_rows[MAXR]; int sol_n;

void init_dlx(){
  nodes=ncells+1;
  for(int i=0;i<=ncells;i++){L[i]=i-1;R[i]=i+1;U[i]=i;D[i]=i;SZ[i]=0;COL[i]=i;}
  L[0]=ncells;R[ncells]=0;
}
void addrow(int rid){
  int first=nodes;
  for(int k=0;k<7;k++){
    int c=1+rid_cells[rid][k];
    int nd=nodes++;
    COL[nd]=c;ROW[nd]=rid;
    U[nd]=U[c];D[nd]=c;D[U[c]]=nd;U[c]=nd;SZ[c]++;
    if(k==0){L[nd]=nd;R[nd]=nd;}
    else {L[nd]=L[first];R[nd]=first;R[L[first]]=nd;L[first]=nd;}
  }
}
void cover(int c){
  L[R[c]]=L[c];R[L[c]]=R[c];
  for(int i=D[c];i!=c;i=D[i]) for(int j=R[i];j!=i;j=R[j]){U[D[j]]=U[j];D[U[j]]=D[j];SZ[COL[j]]--;}
}
void uncover(int c){
  for(int i=U[c];i!=c;i=U[i]) for(int j=L[i];j!=i;j=L[j]){SZ[COL[j]]++;U[D[j]]=j;D[U[j]]=j;}
  L[R[c]]=c;R[L[c]]=c;
}
int search(){
  if(++nodecount>nodelimit){abortflag=1;return -1;}
  if((nodecount&2047)==0){ if((double)(clock()-t0)/CLOCKS_PER_SEC>tlimit){abortflag=1;return -1;} }
  if(R[0]==0){ sol_n=nchosen; for(int i=0;i<nchosen;i++)sol_rows[i]=chosen[i]; solfound=1; return 0; }
  int best=-1,bs=1<<30,nb=0,cands[64];
  for(int c=R[0];c;c=R[c]){ int s=SZ[c];
    if(s<bs){bs=s;best=c;nb=0;cands[nb++]=c;}
    else if(s==bs&&nb<64)cands[nb++]=c; }
  int c = (nb>1)? cands[rand()%nb] : best;
  if(bs==0){ if(allowance==0)return -1; allowance--; cover(c); int r=search(); uncover(c); allowance++; return r; }
  for(int i=D[c];i!=c;i=D[i]){
    chosen[nchosen++]=ROW[i];
    for(int j=R[i];j!=i;j=R[j]) cover(COL[j]);
    cover(c);
    if(search()==0) return 0;
    uncover(c);
    for(int j=L[i];j!=i;j=L[j]) uncover(COL[j]);
    nchosen--;
    if(abortflag) return -1;
  }
  if(allowance>0){ allowance--; cover(c); int r=search(); uncover(c); allowance++; if(r==0)return 0; }
  return -1;
}

int main(int argc,char**argv){
  // args: regionfile allowance seed nodelimit timelimit outputfile
  const char* rf=argv[1];
  int allow=atoi(argv[2]);
  unsigned seed=atoi(argv[3]);
  nodelimit=atoll(argv[4]);
  tlimit=atof(argv[5]);
  const char* of=argv[6];
  srand(seed);
  genorients();
  for(int i=0;i<4096;i++)mapidx[i]=-1;
  FILE*f=fopen(rf,"r");
  int xs[MAXC],ys[MAXC]; ncells=0;
  int x,y;
  while(fscanf(f,"%d %d",&x,&y)==2){ xs[ncells]=x;ys[ncells]=y; mapidx[x*64+y]=ncells; ncells++; }
  fclose(f);
  // build rows
  nrows=0;
  for(int o=0;o<NOR;o++){
    int mw=0,mh=0; for(int k=0;k<7;k++){if(ORN[o][k][0]>mw)mw=ORN[o][k][0];if(ORN[o][k][1]>mh)mh=ORN[o][k][1];}
    for(int dx=-mw;dx<64;dx++)for(int dy=-mh;dy<64;dy++){
      int ok=1; int cc[7];
      for(int k=0;k<7;k++){int px=dx+ORN[o][k][0],py=dy+ORN[o][k][1]; if(px<0||py<0||px>=64||py>=64){ok=0;break;} int id=mapidx[px*64+py]; if(id<0){ok=0;break;} cc[k]=id;}
      if(ok){ if(nrows>=MAXR){printf("TOOMANYROWS\n");return 1;} for(int k=0;k<7;k++)rid_cells[nrows][k]=cc[k]; nrows++; }
    }
  }
  if(getenv("DBG2")){int cnt=0;for(int i=0;i<nrows;i++){for(int k=0;k<7;k++)if(rid_cells[i][k]==195){cnt++;printf("row %d: ",i);for(int q=0;q<7;q++)printf("(%d,%d)",xs[rid_cells[i][q]],ys[rid_cells[i][q]]);printf("\n");break;}}printf("rows with cell195: %d\n",cnt);}
  // shuffle rows
  for(int i=nrows-1;i>0;i--){int j=rand()%(i+1); for(int k=0;k<7;k++){int t=rid_cells[i][k];rid_cells[i][k]=rid_cells[j][k];rid_cells[j][k]=t;}}
  init_dlx();
  for(int i=0;i<nrows;i++)addrow(i);
  if(getenv("DBG")){printf("NOR=%d nrows=%d ncells=%d\n",NOR,nrows,ncells);for(int o=0;o<NOR;o++){for(int k=0;k<7;k++)printf("(%d,%d)",ORN[o][k][0],ORN[o][k][1]);printf("\n");}int mn=1<<30;for(int c=1;c<=ncells;c++)if(SZ[c]<mn)mn=SZ[c];printf("minsz=%d\n",mn);for(int c=1;c<=ncells;c++)if(SZ[c]==0)printf("zero col %d -> cell (%d,%d)\n",c,xs[c-1],ys[c-1]);}
  allowance=allow; nodecount=0; nchosen=0; solfound=0; abortflag=0;
  t0=clock();
  search();
  FILE*out=fopen(of,"w");
  if(solfound){
    for(int i=0;i<sol_n;i++){int rid=sol_rows[i];for(int k=0;k<7;k++)fprintf(out,"%d %d ",xs[rid_cells[rid][k]],ys[rid_cells[rid][k]]);fprintf(out,"\n");}
    fclose(out);
    printf("FOUND %d (allowance %d, uncovered %d)\n",sol_n,allow,allow-0);
  } else { fclose(out); printf("NONE allow=%d nodes=%lld\n",allow,nodecount); }
  return 0;
}
