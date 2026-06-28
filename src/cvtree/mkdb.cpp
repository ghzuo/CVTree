/*
 * Copyright (c) 2022  Wenzhou Institute, University of Chinese Academy of
 * Sciences. See the accompanying Manual for the contributors and the way to
 * cite this work. Comments and suggestions welcome. Please contact Dr.
 * Guanghong Zuo <ghzuo@ucas.ac.cn>
 *
 * @Author: Dr. Guanghong Zuo
 * @Date: 2022-03-16 12:10:28
 * @Last Modified By: Dr. Guanghong Zuo
 * @Last Modified Time: 2026-06-03 Wednesday 11:34:40
 */

#include "mkdb.h"

int main(int argc, char *argv[]) {
  // get the input arguments
  Args myargs(argc, argv);

  // get the cvs for the NAN distances
  theInfo("Start check and calculate CVs for " +
          to_string(myargs.flist.size()) + " Genomes");
#pragma omp parallel for
  for (size_t i = 0; i < myargs.flist.size(); ++i) {
    // get the CVs
    myargs.cvopt.calcCV(myargs.flist[i], myargs.klist);
  }
  theInfo("All CVs are obtained");

  // init domains
  vector<pair<size_t, Mdist>> dms(myargs.klist.size());
#pragma omp parallel for ordered
  for (size_t i = 0; i < myargs.klist.size(); ++i) {
    dms[i].first = myargs.klist[i];
    dms[i].second.init(myargs.glist);
    if (!myargs.refdm.empty()) {
      string str = nameWithK(myargs.refdm, dms[i].first);
      dms[i].second.assignByCode(str);
    }
#pragma omp ordered
    theInfo(dms[i].second.info() + " for K=" + to_string(dms[i].first));
  }

  // Calculate the NAN distance
  for (size_t j = 0; j < myargs.klist.size(); ++j) {
    // the K values and matrix
    size_t k = dms[j].first;
    Mdist &dm = dms[j].second;
    // the distance matrix file name
    string fname = nameWithK(myargs.dmName, k);
    mkpath(fname);
    if (dm.hasNAN()) {
      theInfo("Start calculate for K=" + to_string(k));
      // set the cvfile name
      vector<string> cvfile(myargs.flist);
      for (auto &str : cvfile) {
        str = myargs.cvopt.getCVname(str, k);
      }
      try {
        // do the calculation of distance
        myargs.stephandle.execute(cvfile, dm);  
      } catch (...) {
        dm.writemtx(fname);
        exit(1);
      }
      theInfo("End the calculate distance for K=" + to_string(k));
    }
    // output distance matrix
    dm.writemtx(fname);
  }
}

/*********************************************************************/
/******************** End of Main programin **************************/
/*********************************************************************/

Args::Args(int argc, char **argv) : dmName("") {

  memorySize = getMemorySize() * 0.8;

  string listfile("list");
  string methStr("Hao");
  string gdir("");
  string listkval("5 6 7");

  argparse::ArgumentParser parser("mkdb");

  parser.add_argument("-i", "--input")
      .help("Genome list for distance matrix, default: list")
      .default_value(listfile)
      .store_into(listfile)
      .nargs(1);
  parser.add_argument("-V", "--cv-dir")
      .help("Super directory of cv files")
      .default_value(cvopt.cvdir)
      .action([&](const auto &val) { cvopt.cvdir = addsuffix(val, '/'); });
  parser.add_argument("-G", "--genome-dir")
      .help("Input genome file directory")
      .default_value(string(""))
      .action([&](const auto &val) { gdir = addsuffix(val, '/'); });
  parser.add_argument("-r", "--reference")
      .help("Reference distance matrices")
      .store_into(refdm)
      .nargs(1);
  parser.add_argument("-M", "--max-memory")
      .help("Running memory size as G roughly, default 0.8 physical memory")
      .nargs(1)
      .action([&](const auto &val) { memorySize = stod(val) * 1073741824; });
  parser.add_argument("-m", "--method")
      .help("Method for cvtree")
      .choices("Hao", "CVTree", "InterSet", "InterList")
      .default_value(methStr)
      .nargs(1)
      .store_into(methStr);
  parser.add_argument("-k", "--k-values")
      .help("values of k")
      .default_value(listkval)
      .nargs(1)
      .store_into(listkval);
  parser.add_argument("-d", "--distance-matrix")
      .help("Output distance matrix format, default: <Method><Suffix><K>")
      .nargs(1)
      .store_into(dmName);
  parser.add_argument("-q", "--quiet")
      .help("Run command in quiet mode")
      .flag()
      .action([&](const auto &){ theInfo.quiet = true; });
  parser.add_argument("-g", "--genome-type")
      .help("the type of genome file, default: faa")
      .choices("faa", "ffn", "fna")
      .default_value(cvopt.gtype)
      .nargs(1)
      .store_into(cvopt.gtype);

  parser.add_argument("-C", "--grouped-letters")
      .help("Grouped letters, separated by ','")
      .nargs(1)
      .store_into(cvopt.cgfile);

  try {
    parser.parse_args(argc, argv);
  } catch (const std::exception &err) {
    std::cerr << err.what() << std::endl;
    std::cerr << parser;
    exit(1);
  }

  // set the method
  if (methStr == "Hao" || methStr == "CVTree") {
    cvopt.cvmStr = "Hao";
    cvopt.dsmStr = "Cosine";
  } else if (methStr == "InterSet") {
    cvopt.cvmStr = "Count";
    cvopt.dsmStr = "InterSet";
  } else if (methStr == "InterList") {
    cvopt.cvmStr = "Count";
    cvopt.dsmStr = "InterList";
  } else {
    vector<string> mlist;
    separateWord(mlist, methStr);
    if (mlist.size() > 1) {
      cvopt.cvmStr = mlist[0];
      cvopt.dsmStr = mlist[1];
    } else {
      throw runtime_error("Unknow Method: " + methStr);
    }
  }
  cvopt.init();

  // get the kvalue and check
  vector<string> wd;
  separateWord(wd, listkval);
  for (auto &str : wd)
    klist.emplace_back(stoul(str));

  sort(klist.begin(), klist.end());
  uniqueWithOrder(klist);
  cvopt.checkK(klist);

  // get the input file name and genome name
  map<string, string> nameMap;
  readNameMap(listfile, flist, nameMap);
  uniqueWithOrder(flist);

  // get the glist by flist and nameMap
  for (auto &fname : flist) {
    auto iter = nameMap.find(fname);

    // update gfile name
    string sfxstr = getsuffix(fname);
    if (sfxstr != cvopt.gtype && sfxstr != "fasta")
      fname += "." + cvopt.gtype;

    // set the genome name
    if (iter != nameMap.end()) {
      glist.emplace_back(iter->second);
    } else {
      glist.emplace_back(fname);
    }
  }

  // add the super folder
  if (!gdir.empty()) {
    for (auto &fname : flist) {
      fname = gdir + fname;
    }
  }

  // set the output dm name format
  if (dmName.empty()) {
    dmName = "dm/" + methStr + cvopt.cvsuf() + "$.h5";
  }

  //... Get The limit of memory size
  stephandle.setMaxMem(memorySize, flist.size(), klist.size());
}
