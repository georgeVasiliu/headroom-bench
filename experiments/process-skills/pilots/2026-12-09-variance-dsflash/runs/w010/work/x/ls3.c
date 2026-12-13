#include "core.h"
#include <time.h>
static int beu[3001], bev[3001], bne;
static double tlimit;
static int pairs[N*(N-1)/2][2], npairs, perm[N*(N-1)/2];
static void init_pairs(void){ int i,j; npairs=0;
  for(i=0;i<N;i++) for(j=i+1;j<N;j++){ pairs[npairs][0]=i; pairs[npairs][1]=j; perm[npairs]=npairs; npairs++; } }
static void shuffle(int*a,int n){ int i; for(i=n-1;i>0;i--){ int k=rndi(i+1); int t=a[i]; a[i]=a[k]; a[k]=t; } }
static int greedy_add(void){ int i,added=0; shuffle(perm,npairs);
  for(i=0;i<npairs;i++){ int p=perm[i]; int a=pairs[p][0], b=pairs[p][1];
    if(can_add(a,b)){ add_edge(a,b); added++; } } return added; }
/* biased: bipartite pairs first */
static int greedy_biased(int cut){ int i,added=0; int m=0, m2=0; static int first[3001], second[3001];
  for(i=0;i<npairs;i++){ int a=pairs[i][0], b=pairs[i][1];
    if(a<cut && b>=cut) first[m++]=i; else second[m2++]=i; }
  shuffle(first,m); shuffle(second,m2);
  for(i=0;i<m;i++){ int p=first[i]; if(can_add(pairs[p][0],pairs[p][1])){ add_edge(pairs[p][0],pairs[p][1]); added++; } }
  for(i=0;i<m2;i++){ int p=second[i]; if(can_add(pairs[p][0],pairs[p][1])){ add_edge(pairs[p][0],pairs[p][1]); added++; } }
  return added; }
static void set_best(void){ int i; bne=ne; for(i=0;i<ne;i++){ beu[i]=eu[i]; bev[i]=ev[i]; } }
static void load_best(void){ int i; clear_graph(); for(i=0;i<bne;i++) add_edge(beu[i],bev[i]); }
static void save_best(const char*fn){ FILE*f=fopen(fn,"w"); int i;
  for(i=0;i<bne;i++) fprintf(f,"%d %d\n",beu[i],bev[i]); fclose(f); }
int main(int argc,char**argv){
  int i,seed=1,iters=0,noimp=0;
  const char*out=argc>2?argv[2]:"/work/solution.txt";
  tlimit=argc>1?atof(argv[1]):20.0;
  if(argc>3) seed=atoi(argv[3]);
  rs=1234567ULL*(u64)seed+987654321ULL; for(i=0;i<8;i++) rnd();
  init_pairs(); clear_graph(); bne=0;
  clock_t t0=clock();
  while(1){ double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>tlimit*0.2) break;
    int cut=30+rndi(18);
    clear_graph(); greedy_biased(cut);
    if(ne>bne){ set_best(); save_best(out); fprintf(stderr,"init(cut %d) %d\n",cut,bne); } }
  load_best();
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>tlimit) break;
    iters++;
    int k=1+rndi(3);
    for(i=0;i<k && ne>0;i++) del_edge(rndi(ne));
    greedy_add();
    if(ne>bne){ set_best(); save_best(out); fprintf(stderr,"it %d -> %d\n",iters,bne); noimp=0; }
    else { noimp++; if(ne==bne && rndi(3)==0) set_best(); }
    if(noimp>30000){ clear_graph(); greedy_biased(30+rndi(18)); set_best(); save_best(out); noimp=0; }
    load_best();
  }
  fprintf(stderr,"final %d iters %d\n",bne,iters); save_best(out); return 0;
}
