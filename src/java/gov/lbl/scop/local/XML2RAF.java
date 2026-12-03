/*
 * Software to build and maintain SCOPe, https://scop.berkeley.edu/
 *
 * Copyright (C) 2012-2018 The Regents of the University of California
 *
 * For feedback, mailto:scope@compbio.berkeley.edu
 *
 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public
 * License as published by the Free Software Foundation; either
 * Version 2.1 of the License, or (at your option) any later version.
 * This library is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 * Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public
 * License along with this library; if not, write to the Free Software
 * Foundation, Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301
 * USA
 */
package gov.lbl.scop.local;

import java.io.*;
import java.util.*;
import org.strbio.IO;
import org.strbio.io.*;
import org.strbio.local.*;

/**
   Class to run xml2raf.pl
*/
public class XML2RAF extends Program {
    final public String programName() {
        return "/lab/proj/astral/bin/xml2raf1.pl";
    }

    /**
       Returns a Vector of strings, one per RAF line; empty when the
       script ran to its end and wrote no line.  Throws an Exception
       when the script did not run, did not exit with status 0, or
       left no output file.
    */
    final public static Vector<String> getRAFChecked(String fileName) throws Exception {
        if (fileName == null)
            throw new Exception("xml2raf: no file name");
        XML2RAF xr = new XML2RAF();
        Vector<String> rv = new Vector<String>();
        File tmpFile = File.createTempFile("x2r",null);
        tmpFile.delete();
        try {
            String[] input = new String[2];
            input[0] = fileName;
            input[1] = tmpFile.getPath();

            Process p = xr.runBackground(input);
            int status;
            try {
                status = p.waitFor();
            }
            catch (InterruptedException e) {
                p.destroy();
                Thread.currentThread().interrupt();
                throw new Exception("xml2raf interrupted for "+fileName);
            }
            if (status != 0)
                throw new Exception("xml2raf exited with status "+status+" for "+fileName);
            if (!tmpFile.exists())
                throw new Exception("xml2raf left no output for "+fileName);

            BufferedReader infile = IO.openReader(tmpFile.getPath());
            String buffer;
            while ((buffer = infile.readLine()) != null) {
                rv.add(buffer);
            }
            infile.close();
        }
        finally {
            tmpFile.delete();
        }
        return rv;
    }

    /**
       As getRAFChecked, but returns null on any failure.
    */
    final public static Vector<String> getRAF(String fileName) {
        try {
            return getRAFChecked(fileName);
        }
        catch (Exception e) {
            e.printStackTrace();
            return null;
        }
    }

    /**
       test:  prints RAF for a PDBML file
    */
    final public static void main(String[] argv) {
        Vector<String> rv = getRAF(argv[0]);
        if (rv==null)
            System.out.println("no output");
        else {
            for (String s : rv)
                System.out.println(s);
        }
    }
}
