// ta_site_probe.cpp — aligner-free validation tool for the fast_tpp R2 parse.
//
// Builds an exact unique-20-mer index of a single-replicon reference, then places trimmed R1 and R2
// segments directly, so TPP's R2 barcode parse can be audited without bwa in the loop. Reports:
//   - fraction of R1 trimmed segments that place uniquely and land on a genomic TA
//   - fraction of strict-parse vs relaxed-only pairs whose R2 maps concordantly with its R1
//   - TA sites recovered by strict pairs, by strict+relaxed pairs, and by R1 alone (upper bound)
//
// Diagnostic only: no .wig/.counts are produced and the 20-mer placement is not a substitute for
// bwa mem. See docs/R2_UMI_RECOVERY.md for the measurements this tool produced.
//
// Build: g++ -O2 -std=c++17 tools/ta_site_probe.cpp -lz -o ta_site_probe
// Usage: ./ta_site_probe <ref.fna> <R1.fastq.gz> <R2.fastq.gz>

#include <zlib.h>
#include <bits/stdc++.h>
using namespace std;
static int mmfind1(const string& G,int n,const char*H,int m,int mx){if(n<m)return -1;for(int i=0;i<=n-m;++i)if(!memcmp(G.data()+i,H,m))return i;for(int i=0;i<n-m;++i){int c=0;for(int k=0;k<m;++k)if(G[i+k]!=H[k]&&++c>mx)break;if(c<=mx)return i;}return -1;}
struct R{gzFile f;char b[1024];bool next(string&s){if(!gzgets(f,b,1024))return false;gzgets(f,b,1024);s=b;while(!s.empty()&&(s.back()=='\n'||s.back()=='\r'))s.pop_back();gzgets(f,b,1024);gzgets(f,b,1024);return true;}};
static int code(char c){switch(c){case 'A':return 0;case 'C':return 1;case 'G':return 2;case 'T':return 3;}return -1;}
static bool key(const string&s,int o,uint64_t&k){k=0;for(int i=0;i<20;i++){int c=code(s[o+i]);if(c<0)return false;k=k<<2|c;}return true;}
static string rc(const string&s){string r(s.rbegin(),s.rend());for(char&c:r)c=c=='A'?'T':c=='T'?'A':c=='C'?'G':c=='G'?'C':'N';return r;}
int main(int argc,char**argv){
 string g,l;ifstream rf(argv[1]);bool h=false;while(getline(rf,l)){if(l[0]=='>'){if(h)break;h=true;continue;}for(char c:l)if(c!='\r')g+=toupper(c);}
 unordered_map<uint64_t,int> idx;idx.reserve(12000000); // value: pos(1-based)*2+strand, -1 multi
 for(size_t i=0;i+20<=g.size();i++){uint64_t k;if(!key(g,i,k))continue;auto it=idx.find(k);if(it==idx.end())idx[k]=(i+1)*2;else it->second=-1;
   string r=rc(g.substr(i,20));if(key(r,0,k)){auto it2=idx.find(k);if(it2==idx.end())idx[k]=(i+1)*2+1;else it2->second=-1;}}
 cerr<<"genome "<<g.size()<<" idx "<<idx.size()<<"\n";
 auto loc=[&](const string&s,int&site,int&strand,int&p5)->bool{ if(s.size()<20)return false;uint64_t k;if(!key(s,0,k))return false;auto it=idx.find(k);if(it==idx.end()||it->second<0)return false;int p=it->second/2,st=it->second%2;
   if(st==0){site=p-2;strand=0;p5=p;}else{site=p+20;strand=1;p5=p+19;}return true;};
 R a{gzopen(argv[2],"rb")},b{gzopen(argv[3],"rb")};string r1,r2;
 const char*TN="ACTTATCAGCCAACCTGTTA";const char*AD2="TACCACGACCA";const char*c1="GATGGCCGGTGGATTTGTG";const char*c2="TGGTCGTGGTAT";const char*c3="TAACAGGTTGGCTGATAAG";
 long tot=0,trim=0,r1loc=0,r1TA=0,strict=0,strictR2ok=0,relax=0,relaxR2ok=0,relaxAny=0;
 set<int> sAll,sStrict,sRelax; map<int,long> cAll,cStrict;
 while(a.next(r1)&&b.next(r2)){tot++;int n=r1.size();int x=mmfind1(r1,n,TN,20,1),y=mmfind1(r1,n,AD2,11,1);if(x<0||x>20)continue;int gs=x+20,ge=y!=-1?y:n;if(ge-gs<20)continue;trim++;
  string t1=r1.substr(gs,ge-gs);int site,str,p5;bool ok1=loc(t1,site,str,p5);bool ta=false;
  if(ok1){r1loc++;if(site>=1&&site+1<= (int)g.size()&&g[site-1]=='T'&&g[site]=='A'){r1TA++;ta=true;sAll.insert(site);cAll[site]++;}}
  int m=r2.size();int a2=mmfind1(r2,m,c1,19,1),b2=mmfind1(r2,m,c2,12,1),cc=mmfind1(r2,m,c3,19,1);
  bool sp=!(a2==-1||b2<a2+19+5||b2>a2+19+15);
  // relaxed: const2 <=2mm located in 28..36
  int rb=-1;for(int i=28;i<=36&&i+12<=m;i++){int c=0;for(int k=0;k<12;k++)if(r2[i+k]!=c2[k])c++;if(c<=2){rb=i;break;}}
  auto r2check=[&](int gstart)->bool{int gend=m;int c3p=mmfind1(r2,m,c3,19,1);if(c3p!=-1&&c3p-gstart>20)gend=c3p;if(gend-gstart<20)return false;string g2=r2.substr(gstart,gend-gstart);int s2,st2,q5;if(!loc(g2,s2,st2,q5))return false;return ok1&&st2!=str&&abs(q5-p5)<1500;};
  if(sp){strict++;if(r2check(b2+12)){strictR2ok++;if(ta){sStrict.insert(site);cStrict[site]++;}}}
  else if(rb>=0){relax++;if(r2check(rb+12)){relaxR2ok++;if(ta)sRelax.insert(site);}}
 }
 printf("pairs %ld trimmed %ld R1_located_unique20mer %ld R1_on_TA %ld\n",tot,trim,r1loc,r1TA);
 printf("strict R2 parse %ld (%.1f%% of trimmed), of which R2 genomic pairs with R1: %ld\n",strict,100.0*strict/trim,strictR2ok);
 printf("relaxed-only R2 parse %ld (%.1f%%), of which R2 genomic pairs with R1: %ld\n",relax,100.0*relax/trim,relaxR2ok);
 set<int> u=sStrict;u.insert(sRelax.begin(),sRelax.end());
 printf("TA sites: all-R1 %zu, strict-pairs %zu, strict+relaxed %zu\n",sAll.size(),sStrict.size(),u.size());
 // sites in all-R1 not in strict: their read counts
 vector<long> extra;for(auto&kv:cAll)if(!sStrict.count(kv.first))extra.push_back(kv.second);sort(extra.rbegin(),extra.rend());
 printf("R1-only extra sites: %zu; top counts:",extra.size());for(size_t i=0;i<min<size_t>(15,extra.size());i++)printf(" %ld",extra[i]);printf("\n");
 long s1=0;for(long v:extra)if(v==1)s1++;printf("extra sites with 1 read: %ld\n",s1);
}
