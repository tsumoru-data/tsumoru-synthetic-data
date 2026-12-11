/*------------------------------------------------------------------------------
  Convert the XPT datasets in one folder to SAS datasets (.sas7bdat).

  The repository ships XPT (SAS transport version 5) files, which SAS reads
  directly. Run this program to make .sas7bdat copies of every dataset in an
  xpt folder, for example strule/sdtm/xpt.

  Set the two paths below, then run. Repeat for each folder you need.
------------------------------------------------------------------------------*/

%let xptdir = /path/to/tsumoru-synthetic-data/strule/sdtm/xpt;
%let outdir = /path/to/output/strule/sdtm;

options dlcreatedir;
libname out "&outdir.";

/* each XPT file holds one dataset, so read the files one at a time */
filename xdir "&xptdir.";

data _xpt_files;
  length fname $256;
  did = dopen('xdir');
  do i = 1 to dnum(did);
    fname = dread(did, i);
    if lowcase(scan(fname, -1, '.')) = 'xpt' then output;
  end;
  rc = dclose(did);
  keep fname;
run;

%macro convert_all;
  %local n i f;
  proc sql noprint;
    select count(*) into :n trimmed from _xpt_files;
    select fname into :f1-:f&n. from _xpt_files;
  quit;

  %do i = 1 %to &n.;
    libname x xport "&xptdir./&&f&i.";
    proc copy in=x out=out memtype=data;
    run;
    libname x clear;
  %end;

  %put NOTE: Converted &n. XPT files to &outdir.;
%mend convert_all;

%convert_all

libname out clear;
filename xdir clear;
