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
   Class to run getChains.pl
*/
public class GetChains extends Program {
    final public String programName() {
        return "/lab/proj/astral/bin/getChains.pl";
    }

    /**
       Returns a HashMap with the keys being the chain ids
       (Character) and the values being the chain types (String).
       The map is empty when the script ran to its end and found no
       chain with a one-letter id (an entry without polymer, or with
       multi-letter chain ids only).  Throws an Exception when the
       script did not run, did not exit with status 0, or left no
       output file.
    */
    final public static HashMap<Character,String> getChainsChecked(String fileName) throws Exception {
        if (fileName == null)
            throw new Exception("getChains: no file name");
        GetChains gc = new GetChains();
        HashMap<Character,String> rv = new HashMap<Character,String>();
        File tmpFile = File.createTempFile("getch",null);
        tmpFile.delete();
        try {
            String[] input = new String[2];
            input[0] = fileName;
            input[1] = tmpFile.getPath();

            Process p = gc.runBackground(input);
            int status;
            try {
                status = p.waitFor();
            }
            catch (InterruptedException e) {
                p.destroy();
                Thread.currentThread().interrupt();
                throw new Exception("getChains interrupted for "+fileName);
            }
            if (status != 0)
                throw new Exception("getChains exited with status "+status+" for "+fileName);
            if (!tmpFile.exists())
                throw new Exception("getChains left no output for "+fileName);

            BufferedReader infile = IO.openReader(tmpFile.getPath());
            String buffer;
            while ((buffer = infile.readLine()) != null) {
                StringTokenizer st = new StringTokenizer(buffer,"\t");
                char c = st.nextToken().charAt(0);
                String chainType = st.nextToken();
                rv.put(new Character(c),chainType);
            }
            infile.close();
        }
        finally {
            tmpFile.delete();
        }
        return rv;
    }

    /**
       As getChainsChecked, but returns null on any failure.
    */
    final public static HashMap<Character,String> getChains(String fileName) {
        try {
            return getChainsChecked(fileName);
        }
        catch (Exception e) {
            e.printStackTrace();
            return null;
        }
    }

    /**
       test:  prints chains for a PDBML file
    */
    final public static void main(String[] argv) {
        HashMap<Character,String> rv = getChains(argv[0]);
        if (rv==null)
            System.out.println("no output");
        else {
            for (Character c : rv.keySet()) {
                System.out.println(c+" "+rv.get(c));
            }
        }
    }
}
