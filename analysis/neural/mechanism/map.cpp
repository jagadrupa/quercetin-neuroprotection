#include <iostream>
#include <string>
#include <fstream>
#include <unordered_map>
#include <algorithm>
using namespace std;
int main(){
 string id,s,line,acc,seq; unordered_multimap<string,string> m;
 ifstream f("probes.txt");
 while(f>>id>>s){m.emplace(s,id);reverse(s.begin(),s.end());for(auto &x:s)x=x=='A'?'T':x=='T'?'A':x=='G'?'C':'G';m.emplace(s,id);}
 auto flushseq=[&](){for(size_t i=0;i+60<=seq.size();i++){auto a=m.equal_range(seq.substr(i,60));for(auto it=a.first;it!=a.second;++it)cout<<it->second<<"\t"<<acc<<"\n";}};
 while(getline(cin,line)){if(line[0]=='>'){flushseq();seq="";acc=line.substr(1,line.find(' ')-1);}else{for(auto x:line)seq+=toupper(x);}}
 flushseq();
}
