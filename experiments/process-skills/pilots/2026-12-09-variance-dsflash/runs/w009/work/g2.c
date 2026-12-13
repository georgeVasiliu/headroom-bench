#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <stdint.h>
#define N 47
#define NC 2209
#define MAXP 40000
static int np=0, pc[MAXP][7], cs_off[NC+1], *cs_list;
static int occ[NC];
static int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static int sh[8][7][2]; static int ns=0;
static void norm(int s[7][2]){int mx=99,my=99;for(int i=0;i<7;i++){if(s[i][0]<mx)mx=s[i][0];if(s[i][1]<my)my=s[i][1];}
 for(int i=0;i<7;i++){s[i][0]-=mx;s[i][1]-=my;}
 for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(s[j][0]<s[i][0]||(s[j][0]==s[i][0]&&s[j][1]<s[i][1])){int a=s[i][0],b=s[i][1];s[i][0]=s[j][0];s[i][1]=s[j][1];s[j][0]=a;s[j][1]=b;}}
static int eq(int a[7][2],int b[7][2]){for(int i=0;i<7;i++)if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1])return 0;return 1;}
static void add(int s[7][2]){int t[7][2];memcpy(t,s,sizeof(t));norm(t);for(int i=0;i<ns;i++)if(eq(sh[i],t))return;memcpy(sh[ns],t,sizeof(t));ns++;}
static uint64_t rs=88172645463325252ULL;
static inline uint64_t rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rn(int n){return (int)(rnd()%(uint64_t)n);}
static int bestn=0; static int bestlist[400];
int main(int argc,char**argv){
  double tl=argc>1?atof(argv[1]):1.0; rs^=(uint64_t)(argc>2?atoi(argv[2]):1)*2654435761u+12345;
  int cur[7][2]; memcpy(cur,base,sizeof(cur));
  for(int r=0;r<4;r++){int nx[7][2];for(int i=0;i<7;i++){nx[i][0]=cur[i][1];nx[i][1]=-cur[i][0];}memcpy(cur,nx,sizeof(cur));
    add(cur);int rf[7][2];for(int i=0;i<7;i++){rf[i][0]=-cur[i][0];rf[i][1]=cur[i][1];}add(rf);}
  for(int s=0;s<ns;s++){int w=0,h=0;for(int i=0;i<7;i++){if(sh[s][i][0]>w)w=sh[s][i][0];if(sh[s][i][1]>h)h=sh[s][i][1];}
    for(int dx=0;dx+w<N;dx++)for(int dy=0;dy+h<N;dy++){for(int i=0;i<7;i++)pc[np][i]=(sh[s][i][1]+dy)*N+(sh[s][i][0]+dx);np++;}}
  memset(cs_off,0,sizeof(int)*(NC+1));
  for(int p=0;p<np;p++)for(int i=0;i<7;i++)cs_off[pc[p][i]+1]++;
  for(int c=0;c<NC;c++)cs_off[c+1]+=cs_off[c];
  cs_list=malloc(sizeof(int)*cs_off[NC]);
  int*fill=malloc(sizeof(int)*NC);memcpy(fill,cs_off,sizeof(int)*NC);
  for(int p=0;p<np;p++)for(int i=0;i<7;i++)cs_list[fill[pc[p][i]]++]=p;
  free(fill);
  clock_t t0=clock();
  static int order[NC]; static int placed[400];
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tl){
    memset(occ,0,sizeof(occ));
    for(int i=0;i<NC;i++)order[i]=i;
    for(int i=NC-1;i>0;i--){int j=rn(i+1);int t=order[i];order[i]=order[j];order[j]=t;}
    int npl=0;
    for(int oi=0;oi<NC;oi++){
      int c=order[oi];
      if(occ[c]) continue;
      int m=0; static int cd[4096];
      for(int k=cs_off[c];k<cs_off[c+1];k++){
        int q=cs_list[k]; int ok=1;
        for(int j=0;j<7;j++) if(occ[pc[q][j]]){ok=0;break;}
        if(ok) cd[m++]=q;
      }
      if(!m) continue;
      int q=cd[rn(m)];
      for(int j=0;j<7;j++) occ[pc[q][j]]=1;
      placed[npl++]=q;
    }
    if(npl>bestn){ bestn=npl; memcpy(bestlist,placed,sizeof(int)*npl);
      FILE*f=fopen("/work/sol2.txt","w");
      for(int i=0;i<npl;i++){int p=bestlist[i];for(int j=0;j<7;j++){fprintf(f,"%d %d",pc[p][j]%N,pc[p][j]/N);if(j<6)fputc(' ',f);}fputc('\n',f);}
      fclose(f);
      fprintf(stderr,"%d\n",bestn);
    }
  }
  return 0;
}
