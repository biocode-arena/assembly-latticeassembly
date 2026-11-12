#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <utility>
#include <vector>
using namespace std;
static uint64_t mix(uint64_t x){x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;x^=x>>27;x*=0x94d049bb133111ebULL;return x^(x>>31);}
static int base(char c){switch(c){case 'A':case 'a':return 0;case 'C':case 'c':return 1;case 'G':case 'g':return 2;case 'T':case 't':return 3;default:return -1;}}
struct Set {
 vector<uint64_t> key; size_t mask,used=0;
 Set():key(1<<20),mask(key.size()-1){}
 size_t find(uint64_t x)const{size_t i=mix(x)&mask;x++;while(key[i]&&key[i]!=x)i=(i+1)&mask;return i;}
 void grow(){auto old=move(key);key=vector<uint64_t>(old.size()*2);mask=key.size()-1;for(auto x:old)if(x)key[find(x-1)]=x;}
 void add(uint64_t x){auto i=find(x);if(key[i])return;if((used+1)*10>key.size()*7){if(key.size()>=(1ULL<<30))return;grow();i=find(x);}key[i]=x+1;used++;}
 bool contains(uint64_t x)const{return key[find(x)]!=0;}
};
static constexpr uint64_t mask=(1ULL<<62)-1;
static void add(Set&t,const string&s,size_t a,size_t b){uint64_t f=0,r=0;int len=0;for(size_t j=a;j<b;j++){int x=base(s[j]);if(x<0){len=0;f=r=0;continue;}f=((f<<2)|x)&mask;r=(r>>2)|(uint64_t(3-x)<<60);if(++len>=31)t.add(min(f,r));}}
struct Item { string s; int source; double cov; };
int main(int argc,char**argv){if(argc!=4)return 2;vector<Item> seqs;for(int a=1;a<=2;a++){ifstream f(argv[a]);if(!f)return 2;string l,s;double cov=0;while(getline(f,l)){if(!l.empty()&&l[0]=='>'){if(s.size()>=500)seqs.push_back({move(s),a,cov});s.clear();cov=0;auto pos=l.find(" cov=");if(pos!=string::npos)cov=atof(l.c_str()+pos+5);}else s+=l;}if(s.size()>=500)seqs.push_back({move(s),a,cov});}
 stable_sort(seqs.begin(),seqs.end(),[](auto &x,auto &y){bool a=x.source==1 && x.cov>=10,b=y.source==1 && y.cov>=10;if(a!=b)return a;return x.s.size()>y.s.size();});ofstream out(argv[3]);if(!out)return 2;Set table;uint64_t n=0,bp=0,source[3]={0,0,0};
 for(auto &entry:seqs){const string&s=entry.s;
 if(entry.source==1 && entry.cov>=10){out<<">contig_"<<++n<<" len="<<s.size()<<'\n';for(size_t i=0;i<s.size();i+=80)out<<s.substr(i,80)<<'\n';bp+=s.size();source[entry.source]+=s.size();add(table,s,0,s.size());continue;}
 uint64_t f=0,r=0;int len=0;size_t start=0;bool in=false;vector<pair<size_t,size_t>> chunks;
 for(size_t i=0;i<s.size();i++){int x=base(s[i]);bool unseen=false;if(x>=0){f=((f<<2)|x)&mask;r=(r>>2)|(uint64_t(3-x)<<60);if(++len>=31)unseen=!table.contains(min(f,r));}else{len=0;f=r=0;}if(unseen&&!in){start=i-30;in=true;}if(!unseen&&in){chunks.emplace_back(start,i);in=false;}}
 if(in)chunks.emplace_back(start,s.size());
 for(auto [a,b]:chunks){if(b-a<500)continue;out<<">contig_"<<++n<<" len="<<(b-a)<<'\n';for(size_t i=a;i<b;i+=80)out<<s.substr(i,min<size_t>(80,b-i))<<'\n';bp+=b-a;source[entry.source]+=b-a;add(table,s,a,b);}}
 cerr<<"merged "<<n<<" contigs, "<<bp<<" bp (source 1: "<<source[1]<<", source 2: "<<source[2]<<")\n";
}
