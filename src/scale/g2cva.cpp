/*
 * Copyright (c) 2022  Wenzhou Institute, University of Chinese Academy of
 * Sciences. See the accompanying Manual for the contributors and the way to
 * cite this work. Comments and suggestions welcome. Please contact Dr.
 * Guanghong Zuo <ghzuo@ucas.ac.cn>
 *
 * @Author: Dr. Guanghong Zuo
 * @Date: 2022-03-16 12:10:27
 * @Last Modified By: Dr. Guanghong Zuo
 * @Last Modified Time: 2026-06-15 Monday 21:00:16
 */

#include "g2cva.h"

int main(int argc, char *argv[]) {
  // get the input arguments
  Args myargs(argc, argv);

  // init the distance matrix by species list
  CVArrayWrite cva(myargs.fname, myargs.keepcache);
  cva.fillCV(myargs.cmeth, myargs.flist, myargs.glist, myargs.k);

  // output the condese cv array
  cva.writecva();
}

/*********************************************************************/
/******************** End of Main programin **************************/
/*********************************************************************/

Args::Args(int argc, char **argv) : k(6), keepcache(false) {

  string listfile("list");
  string gtype("faa");
  string gdir("");
  string cvdir("");
  string pdir("cvdb/");
  string methStr("Hao");

  argparse::ArgumentParser parser("g2cva", "1.0",
                                  argparse::default_arguments::help);
  parser.add_argument("-G", "--genome-dir")
      .help("Input genome file directory")
      .default_value(gdir)
      .nargs(1)
      .store_into(gdir);
  parser.add_argument("-i", "--list")
      .help("Input species list, default: list")
      .default_value(listfile)
      .nargs(1)
      .store_into(listfile);
  parser.add_argument("-V", "--cv-dir")
      .help("Super directory for CVs")
      .default_value(cvdir)
      .nargs(1)
      .store_into(cvdir);
  parser.add_argument("-g", "--genome-type")
      .help("Type of genome file, default: faa")
      .choices("faa", "ffn", "fna")
      .default_value(gtype)
      .nargs(1)
      .store_into(gtype);
  parser.add_argument("-k", "--k-value")
      .help("Values of k, default: K = 6")
      .default_value(k)
      .nargs(1)
      .store_into(k);
  parser.add_argument("-m", "--method")
      .help("Method for cvtree, default: Hao")
      .default_value(methStr)
      .nargs(1)
      .store_into(methStr);
  parser.add_argument("-o", "--output")
      .help("Output file name, default: cvdb/<gtype>.<meth>k")
      .nargs(1)
      .store_into(fname);
  parser.add_argument("-K", "--keep-cache")
      .help("Keep the running cache, default: No")
      .default_value(false)
      .implicit_value(true)
      .store_into(keepcache);
  parser.add_argument("-q", "--quiet")
      .help("run command in quiet mode")
      .nargs(0)
      .action([](const auto &) { theInfo.quiet = true; });

  try {
    parser.parse_args(argc, argv);
  } catch (const std::exception &err) {
    std::cerr << err.what() << std::endl;
    std::cerr << parser << std::endl;
    exit(1);
  }

  if (!gdir.empty())
    addsuffix(gdir, '/');
  if (!cvdir.empty())
    addsuffix(cvdir, '/');

  // set the method
  cmeth = CVmeth::create(methStr, cvdir, gtype);

  // check the K value
  cmeth->checkK(k);

 // read the genome list
  map<string, string> nameMap;
  readNameMap(listfile, flist, nameMap);
  uniqueWithOrder(flist);

  // get the glist by flist and nameMap
  unsigned ndx(0);
  for (auto &fname : flist) {
    auto iter = nameMap.find(fname);

    // delete the suffix of file
    if (getsuffix(fname) == gtype)
      fname = delsuffix(fname);

    // get the CV info
    if (iter != nameMap.end()) {
      glist.emplace_back(iter->second, ndx++);
    } else {
      glist.emplace_back(getFileName(fname), ndx++);
    }
  }

  // add the surper directory of genome
  if(!gdir.empty()){
    for(auto& fn : flist){
      fn = gdir + fn;
    }
  }

  // set the outfile name
  if (fname.empty()) {
    fname = "cvdb/" + cmeth->cvsuff.substr(1) + to_string(k);
  }
};
