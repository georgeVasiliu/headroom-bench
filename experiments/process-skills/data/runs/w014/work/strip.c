#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
int ori[8][7][2]; int nori=0;
void addori(int s[7][2]){int mx=99,my=99;for(int i=0;i<7;i++){if(s[i][0]<mx)mx=s[i][0];if(s[i][1]<my)my=s[i][1];}
 int t[7][2];for(int i=0;i<7;i++){t[i][0]=s[i][0]-mx;t[i][1]=s[i][1]-my;}
 for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(t[j][0]<t[i][0]||(t[j][0]==t[i][0]&&t[j][1]<t[i][1])){int a=t[i][0],b=t[i][1];t[i][0]=t[j][0];t[i][1]=t[j][1];t[j][0]=a;t[j][1]=b;}
 for(int k=0;k<nori;k++){int eq=1;for(int i=0;i<7;i++)if(ori[k][i][0]!=t[i][0]||ori[k][i][1]!=t[i][1]){eq=0;break;}if(eq)return;}
 memcpy(ori[nori],t,sizeof(t));nori++;}
void build(){int cur[7][2];memcpy(cur,P,sizeof(P));for(int r=0;r<4;r++){int nxt[7][2];for(int i=0;i<7;i++){nxt[i][0]=cur[i][1];nxt[i][1]=-cur[i][0];}addori(nxt);
 int mir[7][2];for(int i=0;i<7;i++){mir[i][0]=-nxt[i][0];mir[i][1]=nxt[i][1];}addori(mir);memcpy(cur,nxt,sizeof(nxt));}}
/* region = rectangle WxH at origin */
int W,H,NC; int pl[40000][7]; int npl; int cs[4000],cl[300000];
unsigned char occ[4000]; int fp[600][7]; int nfp=0,bfp[600][7],nbfp=0;
int order[4000],deg[4000],rmap[4000];
long long nodes,limit;
int cmp(const void*a,const void*b){return deg[*(int*)a]-deg[*(int*)b];}
void dfs(int depth){
 if(nfp>nbfp){nbfp=nfp;memcpy(bfp,fp,sizeof(int)*7*nfp);}
 if(nodes++>limit)return;
 int fe=-1; for(int i=0;i<NC;i++){int c=order[i]; if(!occ[c]){fe=c;break;}}
 if(fe<0)return;
 int cnt=0; for(int i=0;i<NC;i++) if(!occ[order[i]])cnt++;
 if(depth+cnt/7<=nbfp)return;
 for(int k=cs[fe];k<cs[fe+1];k++){int q=cl[k];int ok=1;
  for(int j=0;j<7;j++)if(occ[pl[q][j]]){ok=0;break;}
  if(!ok)continue;
  for(int j=0;j<7;j++){occ[pl[q][j]]=1;fp[nfp][j]=pl[q][j];}
  nfp++; dfs(depth+1); nfp--;
  for(int j=0;j<7;j++)occ[pl[q][j]]=0;
  if(nodes>limit)return;}
 occ[fe]=2; dfs(depth); occ[fe]=0;
}
int main(int argc,char**argv){
 build();
 W=atoi(argv[1]);H=atoi(argv[2]);limit=atoll(argv[3]);NC=W*H;
 npl=0;
 for(int o=0;o<nori;o++){int mw=0,mh=0;
  for(int j=0;j<7;j++){if(ori[o][j][0]>mw)mw=ori[o][j][0];if(ori[o][j][1]>mh)mh=ori[o][j][1];}
  for(int dx=0;dx+mw<W;dx++)for(int dy=0;dy+mh<H;dy++){
   for(int j=0;j<7;j++)pl[npl][j]=(ori[o][j][1]+dy)*W+(ori[o][j][0]+dx);
   npl++;}}
 int cnt[4000];memset(cnt,0,sizeof(int)*NC);
 for(int p=0;p<npl;p++)for(int j=0;j<7;j++)cnt[pl[p][j]]++;
 cs[0]=0;for(int c=0;c<NC;c++)cs[c+1]=cs[c]+cnt[c];
 int fill[4000];memcpy(fill,cs,sizeof(int)*NC);
 for(int p=0;p<npl;p++)for(int j=0;j<7;j++)cl[fill[pl[p][j]]++]=p;
 for(int c=0;c<NC;c++){order[c]=c;int d=0;
  for(int k=cs[c];k<cs[c+1];k++){int q=cl[k];int ok=1;for(int j=0;j<7;j++)if(occ[pl[q][j]]){ok=0;break;}if(ok)d++;}
  deg[c]=d;}
 memset(occ,0,sizeof(occ));
 qsort(order,NC,sizeof(int),cmp);
 nodes=0;nfp=0;nbfp=0;
 clock_t t0=clock();
 dfs(0);
 printf("%dx%d (area %d = %d*7+%d) best=%d nodes=%lld %.1fs\n",W,H,NC,NC/7,NC%7,nbfp,nodes,(double)(clock()-t0)/CLOCKS_PER_SEC);
 return 0;
}
