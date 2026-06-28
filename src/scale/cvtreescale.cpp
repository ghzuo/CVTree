/*
 * Copyright (c) 2022  Wenzhou Institute, University of Chinese Academy of
 * Sciences. See the accompanying Manual for the contributors and the way to
 * cite this work. Comments and suggestions welcome. Please contact Dr.
 * Guanghong Zuo <ghzuo@ucas.ac.cn>
 *
 * @Author: Dr. Guanghong Zuo
 * @Date: 2022-03-16 12:10:27
 * @Last Modified By: Dr. Guanghong Zuo
 * @Last Modified Time: 2026-06-15 Monday 21:00:51
 */

#include "cvtreescale.h"

int main(int argc, char *argv[]) {
  // get the input arguments
  Args myargs(argc, argv);

  // initial the distance matrix
  Mdist dm;
  dm.init(CVGinfo2Gname(myargs.glist));

  // assign the dm by reference DMs
  dm.assign(myargs.refdb);
  theInfo(dm.info());

  // init the distance matrix by species list
  if (dm.hasNAN()) {
    vector<CVArrayRead *> cvalist;
    if (!myargs.refdb.empty()) {
      vector<string> reflist;
      separateWord(reflist, myargs.refdb);
      for (auto nm : reflist) {
        auto cva = new CVArrayRead(nm);
        if (cva->ndxtran(myargs.glist) > 0) {
          cvalist.emplace_back(cva);
          theInfo("There are " + to_string(cva->nHit) + " CVs were used in " +
                  nm);
        } else {
          theInfo("No CVs find in " + nm);
          delete cva;
        }
      }
    }

    // obtain cv cache for missing cv
    if (hasNAN(myargs.glist)) {
      theInfo("There are " + to_string(nMissing(myargs.glist)) +
              " CVs missing");

      // get the cv array for the missing genomes
      auto cvaw = new CVArrayWrite(myargs.cvaName);
      cvaw->fillCV(myargs.cmeth, myargs.flist, myargs.glist, myargs.k);
      cvaw->writecva();
      delete cvaw;
      theInfo("Obtained all missing CVs");

      // add new cv array into list
      auto cvar = new CVArrayRead(myargs.cvaName);
      cvar->ndxtran(myargs.glist);
      cvar->getIntroDist(myargs.dmeth, dm);
      theInfo("Obtained the intro-distance for missing CVs");

      // for inter block distance if has reference database
      if (!cvalist.empty()) {
        cvalist.emplace_back(cvar);
      } else {
        delete cvar;
      }
    } else {
      theInfo("Obtained all distance from reference databases");
    }

    // get the inter distance
    if (cvalist.size() > 1) {
      for (auto ita = cvalist.begin(); ita != cvalist.end(); ++ita) {
        for (auto itb = ita + 1; itb != cvalist.end(); ++itb) {
          (*ita)->getInterDist(myargs.dmeth, **itb, dm);
        }
      }
      theInfo("Obtained the inter-distance between CV arrays");
    }
  }

  // output the distance matrix
  dm.writemtx(myargs.dmName);
  theInfo("Obtain all distance");

  // output the Tree
  Node *aTree = Node::initial();
  myargs.tmeth->tree(aTree, dm);
  aTree->outnwk(myargs.treeName);
  theInfo("Obtain phylogenetic tree");
}

/*********************************************************************/
/******************** End of Main programin **************************/
/*********************************************************************/

Args::Args(int argc, char **argv)
    : cvaName(""), dmName(""), treeName(""), k(6), nboot(0) {

  memorySize = getMemorySize() * 0.8;
  string pdir("cvtree/");
  string listfile("list");
  string methStr("Hao");
  string gtype("faa");
  string gdir("");
  string cvdir(pdir + "cv/");
  string listkval("5 6 7");
  bool refself(false);
  string btdir("resample/");
  int nBoot(0);

  argparse::ArgumentParser parser("cvtreeScl", "1.0",
                                  argparse::default_arguments::help);
  parser.add_argument("-i", "--inlist")
      .help("Genome list for calculating, default: list")
      .default_value(listfile)
      .nargs(1)
      .store_into(listfile);
  parser.add_argument("-G", "--genome-dir")
      .help("Super directory of Input genome file, default: current directory")
      .default_value(gdir)
      .nargs(1)
      .store_into(gdir);
  parser.add_argument("-V", "--cv-dir")
      .help("Super directory of cv files")
      .default_value(cvdir)
      .nargs(1)
      .store_into(cvdir);
  parser.add_argument("-P", "--prefix-dir")
      .help("Prefix directory")
      .default_value(pdir)
      .nargs(1)
      .store_into(pdir);
  parser.add_argument("-k", "--k-value")
      .help("Values of k, default: K = 5 6 7")
      .default_value(listkval)
      .nargs(1)
      .store_into(listkval);
  parser.add_argument("-d", "--distance-matrix")
      .help("Output distance matrix name")
      .nargs(1)
      .store_into(dmName);
  parser.add_argument("-t", "--tree")
      .help("Output newick file name")
      .nargs(1)
      .store_into(treeName);
  parser.add_argument("-m", "--method")
      .help("Select CVTree Method from Hao/InterList/InterSet, default: Hao")
      .default_value(methStr)
      .nargs(1)
      .store_into(methStr);
  parser.add_argument("-M", "--memory")
      .help("Running memory size as G roughly, default 80% of physical memory")
      .nargs(1)
      .store_into(memorySize);
  parser.add_argument("-r", "--ref-db")
      .help("Reference distance matrices, split with ','")
      .nargs(1)
      .store_into(refdb);
  parser.add_argument("-g", "--genome-type")
      .help("Type of genome file [faa/ffn/fna], default: faa")
      .choices("faa", "ffn", "fna")
      .default_value(gtype)
      .nargs(1)
      .store_into(gtype);
  parser.add_argument("-S", "--bootstrap-dir")
      .help("Cache folder for resample, default: resample/")
      .default_value(btdir)
      .nargs(1)
      .store_into(btdir);
  parser.add_argument("-b", "--bootstrap")
      .help("Bootstrap times, default: no bootstrap")
      .default_value(nBoot)
      .nargs(1)
      .store_into(nBoot);
  parser.add_argument("-R", "--ref-self")
      .help("Refer the output distance matrix")
      .nargs(0)
      .action([&refself](const auto &) { refself = true; });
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
  if (!pdir.empty())
    addsuffix(pdir, '/');
  if (!btdir.empty())
    addsuffix(btdir, '/');
  if (parser.is_used("-M") == true)
    memorySize *= 1073741824;

  // check the genome type
  if (gtype != "faa" && gtype != "ffn" && gtype != "fna") {
    cerr << "Only faa/ffn/fna are supported!\n" << endl;
    exit(1);
  }

  // set the method
  if (methStr == "Hao" || methStr == "CVTree") {
    cmeth = CVmeth::create("Hao", cvdir, gtype);
    dmeth = DistMeth4CVA::create("Cosine");
    tmeth = TreeMeth::create("NJ");
  } else if (methStr == "InterSet") {
    cmeth = CVmeth::create("Count", cvdir, gtype);
    dmeth = DistMeth4CVA::create("InterSet");
    tmeth = TreeMeth::create("NJ");
  } else if (methStr == "InterList") {
    cmeth = CVmeth::create("Count", cvdir, gtype);
    dmeth = DistMeth4CVA::create("InterList");
    tmeth = TreeMeth::create("NJ");
  } else {
    vector<string> mlist;
    separateWord(mlist, methStr, ":");
    if (mlist.size() > 1) {
      cmeth = CVmeth::create(mlist[0], cvdir, gtype);
      dmeth = DistMeth4CVA::create(mlist[1]);
      if (mlist.size() > 2) {
        tmeth = TreeMeth::create(mlist[2]);
      } else {
        tmeth = TreeMeth::create("NJ");
      }
    } else {
      cerr << "Unknow Method: " << methStr << endl;
      exit(3);
    }
  }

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

  // set the outfile name
  if (cvaName.empty()) {
    cvaName = pdir + "/cvdb/" + cmeth->cvsuff.substr(1) + to_string(k);
    if (hasSuffix(cvaName, ".gz")) {
      cvaName = delsuffix(cvaName);
    }
  }

  // set the output dm name format
  if (dmName.empty()) {
#ifdef _NETCDF
    dmName = cvaName + "." + dmeth->name + ".nc";
#elif _HDF5
    dmName = cvaName + "." + dmeth->name + ".h5";
#else
    dmName = cvaName + "." + dmeth->name + ".txt";
#endif
  }

  // refer self distance matrix
  if (refself) {
    if (refdb.empty()) {
      refdb = dmName;
    } else {
      refdb += "," + dmName;
    }
  }

  // set the output tree name format
  if (treeName.empty()) {
    treeName = pdir + "tree/" + cmeth->cvsuff.substr(1) + to_string(k) + "." +
               dmeth->name + "." + tmeth->name + ".nwk";
  }
}
