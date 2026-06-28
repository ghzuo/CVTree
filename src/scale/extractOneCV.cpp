/*
 * Copyright (c) 2022
 * Wenzhou Institute, University of Chinese Academy of Sciences.
 * See the accompanying Manual for the contributors and the way to
 * cite this work. Comments and suggestions welcome. Please contact
 * Dr. Guanghong Zuo <ghzuo@ucas.ac.cn>
 *
 * @Author: Dr. Guanghong Zuo
 * @Date: 2022-12-03 21:45:13
 * @Last Modified By: Dr. Guanghong Zuo
 * @Last Modified Time: 2026-06-15 Monday 21:26:11
 */

#include <iostream>
#include <utility>

#include "cvarray.h"
#include <argparse/argparse.hpp>
using namespace std;

int main(int argc, char *argv[]) {

  string gtype = "faa";
  string infile = "cvdb/faa.cv6";
  string query;
  bool kstr = true;

  argparse::ArgumentParser parser("extractOneCV", "1.0",
                                  argparse::default_arguments::help);
  parser.add_argument("-q", "--query")
      .help("The query genome")
      .required()
      .nargs(1)
      .store_into(query);
  parser.add_argument("-i", "--input")
      .help("Input file name, default: cvdb/faa.cv6")
      .default_value(infile)
      .nargs(1)
      .store_into(infile);
  parser.add_argument("-g", "--genome-type")
      .help("The type of genome file, default: faa")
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

  CVArrayRead cvdb(infile);

  CVvec cv;
  float norm = cvdb.getOneCV(query, cv);
  if (isnan(norm)) {
    cout << "Cannot find " << query << " in database " << infile << endl;
  } else {
    cout << "The inner of CV: " << norm << endl;
    cout << "The size  of CV: " << cv.size() << endl;

    for (const auto &cd : cv)
      cout << cd.first << "\t" << cd.second << endl;
  }
}