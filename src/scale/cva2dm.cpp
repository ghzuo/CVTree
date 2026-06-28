/*
 * Copyright (c) 2022  Wenzhou Institute, University of Chinese Academy of
 * Sciences. See the accompanying Manual for the contributors and the way to
 * cite this work. Comments and suggestions welcome. Please contact Dr.
 * Guanghong Zuo <ghzuo@ucas.ac.cn>
 *
 * @Author: Dr. Guanghong Zuo
 * @Date: 2022-03-16 12:10:27
 * @Last Modified By: Dr. Guanghong Zuo
 * @Last Modified Time: 2026-06-15 Monday 21:01:31
 */

#include "cva2dm.h"
#include <argparse/argparse.hpp>

int main(int argc, char *argv[]) {
  // get the input arguments
  Args myargs(argc, argv);

  // read the cv array
  CVArrayRead cva(myargs.infile);

  // initial the distance matrix
  Mdist dm;
  dm.init(cva.gname());

  // get the distance
  cva.getIntroDist(myargs.dmeth, dm);
  // output
  dm.writemtx(myargs.outfile);
}

/*********************************************************************/
/******************** End of Main programin **************************/
/*********************************************************************/

Args::Args(int argc, char **argv)
    : infile("cvdb/faa.cv6"), outfile(""), nboot(0) {

  string methStr("Cosine");

  argparse::ArgumentParser parser("cva2dm", "1.0",
                                  argparse::default_arguments::help);
  parser.add_argument("-i", "--input")
      .help("Input CV array file suffix, default: cvdb/faa.cv6")
      .default_value(infile)
      .nargs(1)
      .store_into(infile);
  parser.add_argument("-o", "--output")
      .help("Output distance matrix file")
      .nargs(1)
      .store_into(outfile);
  parser.add_argument("-m", "--method")
      .help("Distance methods")
      .default_value(methStr)
      .nargs(1)
      .store_into(methStr);
  parser.add_argument("-b", "--bootstrap")
      .help("Do bootstrap for N times, default: zero")
      .default_value(nboot)
      .nargs(1)
      .store_into(nboot);
  parser.add_argument("-q", "--quiet")
      .help("run command in quiet mode")
      .nargs(0)
      .action([](const auto &) { theInfo.quiet = true; });

  try {
    parser.parse_args(argc, argv);
  } catch (const std::exception &err) {
    std::cerr << err.what() << std::endl;
    std::cerr << parser << std::endl;
    std::exit(1);
  }

  // create distance method
  dmeth = DistMeth4CVA::create(methStr);

  // set the output dm name format
  if (outfile.empty()) {
#ifdef _NETCDF
    outfile = infile + "." + methStr + ".nc";
#elif _HDF5
    outfile = infile + "." + methStr + ".h5";
#else
    outfile = infile + "." + methStr + ".txt";
#endif
  }
}

