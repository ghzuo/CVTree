/*
 * Copyright (c) 2022  Wenzhou Institute, University of Chinese Academy of
 * Sciences. See the accompanying Manual for the contributors and the way to
 * cite this work. Comments and suggestions welcome. Please contact Dr.
 * Guanghong Zuo <ghzuo@ucas.ac.cn>
 *
 * @Author: Dr. Guanghong Zuo
 * @Date: 2022-03-16 12:10:27
 * @Last Modified By: Dr. Guanghong Zuo
 * @Last Modified Time: 2026-06-15 Monday 21:25:50
 */

#include "cvarray.h"
#include "cvcache.h"
#include "kstring.h"
#include "readgenome.h"
#include "stringOpt.h"
#include <argparse/argparse.hpp>

void cvdump(const string &);
void cvadump(const string &);
void cvcdump(const string &);
void ndxdump(const string &);

int main(int argc, char *argv[]) {

  string gtype = "faa";
  string infile;
  string ftype("");
  bool kstr = true;

  argparse::ArgumentParser parser("cvxdump", "1.0",
                                  argparse::default_arguments::help);
  parser.add_argument("-t", "--file-type")
      .help("Type of file: cv, cva, cvc, ndx, default: cv")
      .choices("cv", "cva", "cvc", "ndx")
      .nargs(1)
      .store_into(ftype);
  parser.add_argument("-i", "--input")
      .help("Input file name")
      .required()
      .nargs(1)
      .store_into(infile);
  parser.add_argument("-g", "--genome-type")
      .help("Type of genome file, default: faa")
      .choices("faa", "fna", "ffn")
      .default_value(gtype)
      .nargs(1)
      .store_into(gtype);
  parser.add_argument("-n", "--number-code")
      .help("Output the number code instead of the letters")
      .nargs(0)
      .action([&kstr](const auto &) { kstr = false; });

  try {
    parser.parse_args(argc, argv);
  } catch (const std::exception &err) {
    std::cerr << err.what() << std::endl;
    std::cerr << parser << std::endl;
    exit(1);
  }

  // get gene type to read and read gene file
  GeneType mygene(gtype);
  Kstr::init(mygene.letters);

  // get file type
  if (ftype.empty()) {
    ftype = getsuffix(infile);
  }

  if (ftype.compare("cva") == 0) {
    cvadump(infile);
  } else if (ftype.compare("cvc") == 0) {
    cvcdump(infile);
  } else if (ftype.compare("ndx") == 0) {
    ndxdump(infile);
  } else {
    cvdump(infile);
  }
}

void cvdump(const string &infile) {
  CVvec cv;
  cout << "The inner of CV: " << readcv(infile, cv) << endl;
  cout << "The size  of CV: " << cv.size() << endl;

  for (const auto &cd : cv)
    cout << cd.first << "\t" << cd.second << endl;
};

void cvadump(const string &infile) {
  ifstream ifb(infile);
  vector<CVatom> list;
  char buf[8];
  while (ifb.read(buf, sizeof(buf))) {
    if (*reinterpret_cast<int64_t *>(buf) == -1) {
      ifb.read(buf, sizeof(buf));
      cout << "The K is: " << *reinterpret_cast<Kstr *>(buf) << endl;
      for (auto it : list)
        cout << it.index << "\t" << it.value << endl;
      list.clear();
    } else {
      list.emplace_back(*reinterpret_cast<CVatom *>(buf));
    }
  }
  ifb.close();
}

void cvcdump(const string &infile) {
  ifstream fcv(infile.c_str());
  CVbrick cb;
  while (fcv.read(reinterpret_cast<char *>(&cb), sizeof(cb))) {
    cout << cb << endl;
  }
  fcv.close();
}

void ndxdump(const string &infile) {
  ifstream fks(infile.c_str());
  pair<Kstr, size_t> kdx;
  cout << "Kstr"
       << "\t"
       << "length" << endl;
  while (fks.read(reinterpret_cast<char *>(&kdx), sizeof(kdx))) {
    cout << kdx.first << "\t" << kdx.second << endl;
  }
  fks.close();
}