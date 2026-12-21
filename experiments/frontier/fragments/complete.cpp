// Read-only measurements on complete recorded returns to blank.
#include "trajectory.hpp"
using namespace fragments;

int main(int argc,char** argv){
  require(argc>=3,"usage: complete output_dir recorded.rows...");
  vector<string> paths(argv+2,argv+argc);
  sort(paths.begin(),paths.end());
  vector<ostringstream> lines(paths.size()),plots(paths.size()),islands(paths.size()),alive(paths.size());
  #pragma omp parallel for schedule(dynamic,1)
  for(U i=0;i<paths.size();++i){
    Known s(paths[i]);Layout layout(s.g,s.y.size());
    for(U m=0;m<policy.size();++m)for(bool close:{false,true}){
      if(m==policy.size()-1 || (m>=start_pressure && !close))continue;
      Record v(s,layout,m,close);
      v.report(lines[i],plots[i],islands[i],alive[i]);
    }
  }
  ofstream out(string(argv[1])+"/complete.csv"),trace(string(argv[1])+"/complete_trace.csv");
  csv(out,"name","policy","closure","height","live","rolling","revealed_live","revealed_zero",
      "steps","binary","binary_live","implied","implied_live","backward","failed","open","boundary",
      "span","no_live","max_failed","max_open","max_boundary","max_span","end_open","end_boundary",
      "end_cursor","pressure_checks","pressure_choices","cut_choices","cut_live","retired","pre_drop_peak");
  csv(trace,"name","policy","closure","question","ones","zeros","binary","cursor","row",
      "failed","open","boundary","no_live","first","last");
  ofstream after(string(argv[1])+"/islands.csv"),points(string(argv[1])+"/islands_trace.csv");
  csv(after,"name","policy","steps","failed","open","retained","boundary","span",
      "max_retained","max_boundary","max_span","max_optional_live");
  csv(points,"name","policy","question","failed","open","retained","boundary","first","last","optional_live");
  for(U i=0;i<paths.size();++i){
    out<<lines[i].str();trace<<plots[i].str();after<<islands[i].str();points<<alive[i].str();
  }
  require(out && trace && after && points,"output failed");
}
