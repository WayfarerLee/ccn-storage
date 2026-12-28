// Lower bounds on movement among exact minimum parent costs (K=5..14).
// This implementation relaxes correlations among flexible blocks within a family.
#include <algorithm>
#include <array>
#include <iostream>
#include <cstdint>
#include <cstdio>
#include <map>
#include <string>
#include <stdexcept>
#include <fstream>
#include <vector>
using namespace std;
constexpr int N=172,K=14;
using Mask=uint16_t;
using Dom=array<Mask,N+K>;
int nf;bool anchor[N]={};
struct Family{Dom d{};int base=0,rem=0;};
vector<Family>F[K+1];
int w[N],total;
int nbit[1<<K],lowid[1<<K];
int limit,stop;
void require(bool x){if(!x)throw runtime_error("check failed");}
void load(){
 int n=0;cin>>n>>total;require(n==N&&total==767);
 int sum=0;for(auto&i:w){cin>>i;require(i>0);sum+=i;}require(sum==total);
 cin>>nf;require(nf==27);for(int j=0;j<nf;j++){int x=-1;cin>>x;require(x>=0&&x<N&&!anchor[x]&&w[x]==1);anchor[x]=true;}
 for(int k=4;k<=K;k++){
  int idx=0,m=0;cin>>idx>>m;require(k==idx&&m>0);
  F[k].resize(m);
  for(auto&a:F[k]){
   cin>>a.base;require(a.base>=0 && a.base<=767*3 && (k==4 || a.base==0));
   for(int j=0;j<N;j++){int x=-1;cin>>x;require(x>0&&x<(1<<k));a.d[j]=x;}
   int nn=0;for(int j=0;j<k;j++){int x=-1;cin>>x;require(x>=0&&x<=nf);a.d[N+j]=x;nn+=x;}require(nn==nf);
  }
 }
 require(bool(cin));
 for(int x=1;x<(1<<K);x++){
  nbit[x]=1+nbit[x&(x-1)];
  lowid[x]=(x&1)?0:1+lowid[x/2];
 }
}
struct Problem {
 // Ordinary classes with two flexible ends are allowed to stay for free
 // in the inexpensive test. For the 27 special anchors, even a favorable
 // correspondence cannot retain more than either parent's seat count.
 int a[K][K],cc[K][K],nonfree;
 int k; // number of destination groups
 void init(int m,const Dom& d,const Dom&v){
  k=m;nonfree=total;
  for(int x=0;x<k;x++){fill(a[x],a[x]+k,0);fill(cc[x],cc[x]+k,0);}
  for(int i=0;i<N;i++){
   int r=d[i],c=v[i];
   if(!anchor[i]&&nbit[r]>1&&nbit[c]>1){nonfree-=w[i];continue;}
   for(int xx=r;xx;xx&=xx-1)
    for(int yy=c;yy;yy&=yy-1)(anchor[i]?cc:a)[lowid[xx]][lowid[yy]]+=w[i];
  }
  for(int x=0;x<k-1;x++)for(int y=0;y<k;y++){
    cc[x][y]=min({cc[x][y],int(d[N+x]),int(v[N+y])});a[x][y]+=cc[x][y];
  }
 }
 int optimistic(){
  int u[K+1]={},v[K+1]={},p[K+1]={},way[K+1]={};
  for(int i=1;i<=k;i++){
   p[0]=i;int j0=0,dist[K+1];bool seen[K+1]={};fill(dist,dist+k+1,100000000);
   do{
    seen[j0]=true;int h=p[j0],d=100000001,j1=0;
    for(int j=1;j<=k;j++)if(!seen[j]){
     int r=-a[h-1][j-1]-u[h]-v[j];if(r<dist[j]){dist[j]=r;way[j]=j0;}
     if(dist[j]<d){d=dist[j];j1=j;}
    }
    for(int j=0;j<=k;j++)if(seen[j]){u[p[j]]+=d;v[j]-=d;}else dist[j]-=d;
    j0=j1;
   }while(p[j0]!=0);
   do{int j1=way[j0];p[j0]=p[j1];j0=j1;}while(j0);
  }
  // Check the integer dual solution for minimum cost with costs -a.
  int dual=0,primal=0;
  for(int i=1;i<=k;i++){
   dual+=u[i]+v[i];primal-=a[p[i]-1][i-1];
   for(int j=1;j<=k;j++)require(u[i]+v[j]<=-a[i-1][j-1]);
  }
  require(dual==-v[0] && dual==primal);
  return nonfree+dual;
 }
};
// Future pairwise minima give a lower bound on every continuation.
void backward(){
 int bstart=100000;
 for(int k=stop;k>4;k--){
  Problem pb;
  for(auto&a:F[k-1]){
   int best=100000;
   for(auto&v:F[k]){
    pb.init(k,a.d,v.d);
    best=min(best,pb.optimistic()+v.rem);
   }
   a.rem=best;
   if(k==5)bstart=min(bstart,a.base+best);
  }
 }
 cout<<"pair lower "<<bstart<<endl;
}
using Set=map<Dom,int>;
struct Expand:Problem {
 int match[K],budget,past;const Dom* old;const Dom* cur;
 long long nodes=0,leaves=0,survive=0;
 Set* dst;
 // Propagate the set of individually cheapest final parents. If no old
 // minimizer survives, a single change reaches every allowed new parent.
 // The special anchors only pay the capped pairwise movement lower bound.
 void leaf(){
  leaves++;
  Dom q=*cur;int val=nf;for(int x=0;x<k-1;x++)val-=cc[x][lowid[match[x]]];
  for(int i=0;i<N;i++){
   if(anchor[i])continue;
   int r=(*old)[i],z=0,c=(*cur)[i];
   for(int t=r;t;t&=t-1)z|=match[lowid[t]];
   z&=c;
   if(!z){z=c;val+=w[i];if(val>budget)return;}
   q[i]=z;
  }
  if(val>budget)return;
  survive++;
  auto it=dst->emplace(q,past+val);if(!it.second)it.first->second=min(it.first->second,past+val);
 }
 // Complete every injection of k-1 old labels into k new labels capable
 // of reaching the retention threshold. Row maxima ignore collisions.
 void dfs(int rows,int columns,int need){
  nodes++;
  if(!rows){leaf();return;}
  int val=0,row=-1,gap=-1,big=0;
  for(int t=rows;t;t&=t-1){
   int x=lowid[t],high=0,next=0;
   for(int q=columns;q;q&=q-1){
    int v=a[x][lowid[q]];if(v>=high){next=high;high=v;}else next=max(next,v);
   }
   val+=high;
   if(high-next>gap){gap=high-next;row=x;big=high;}
  }
  if(val<need)return;
  require(row>=0);
  for(int t=columns;t;t&=t-1){
   int v=a[row][lowid[t]];if(val-big+v<need)continue;
   match[row]=t&-t;dfs(rows^(1<<row),columns^match[row],need-v);
  }
 }
 void run(int m,const Dom&d,int cost,const Family&v,Set&out){
  budget=limit-cost-v.rem;if(budget<0)return;
  past=cost;
  init(m,d,v.d);
  if(optimistic()>budget)return;
  old=&d;cur=&v.d;dst=&out;
  dfs((1<<(k-1))-1,(1<<k)-1,nonfree-budget);
 }
};
// Only the cheapest prefix with a given array of terminal sets and
// anchor capacities matters. Parent labels are local to their own K.
bool excluded(){
 Set states,next;
 for(auto&a:F[4])if(a.base+a.rem<=limit){
   auto it=states.emplace(a.d,a.base);if(!it.second)it.first->second=min(it.first->second,a.base);
 }
 for(int k=5;k<=stop;k++){
  Expand a;
  next.clear();
  int best=limit+1;
  for(auto&v:F[k]){
   Set tmp;
   for(const auto&pair:states)a.run(k,pair.first,pair.second,v,tmp);
   for(const auto&pair:tmp){
    best=min(best,pair.second);
    auto it=next.emplace(pair);if(!it.second)it.first->second=min(it.first->second,pair.second);
   }
  }
  cout<<"K "<<k<<" input "<<states.size()<<" nodes "<<a.nodes<<" leaves "<<a.leaves<<" survive "<<a.survive<<" states "<<next.size()<<" minimum "<<best<<endl;
  if(next.empty())return true;
  states.swap(next);
 }
 return false;
}
int main(int argc,char**argv){
 if(argc!=3)return 2;
 stop=stoi(argv[1]);limit=stoi(argv[2]);require(stop>=5&&stop<=K&&limit>0);
 load();backward();
 if(!excluded()){cout<<"retained "<<stop<<" "<<limit<<endl;return 3;}
 cout<<"excluded "<<stop<<" "<<limit<<endl;
}
