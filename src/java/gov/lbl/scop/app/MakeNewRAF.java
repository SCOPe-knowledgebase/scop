/*
 * Software to build and maintain SCOPe, https://scop.berkeley.edu/
 *
 * Copyright (C) 2012-2021 The Regents of the University of California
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
package gov.lbl.scop.app;

import java.sql.*;
import java.io.*;
import java.util.*;
import java.text.*;
import org.strbio.io.*;
import org.strbio.local.*;
import org.strbio.math.*;
import org.strbio.mol.*;
import org.strbio.util.*;
import org.strbio.IO;
import gov.lbl.scop.local.*;

/**
   Add chains and make new RAF lines for all files that don't have one.
*/
public class MakeNewRAF {
    final public static int lookupChain(int releaseID,
                                        char chainCode) throws Exception {
        Statement stmt = LocalSQL.createStatement();
        ResultSet rs = stmt.executeQuery("select id from pdb_chain where pdb_release_id="+releaseID+" and chain=\""+chainCode+"\"");
        if (rs.next()) {
            int rv = rs.getInt(1);
            stmt.close();
            return rv;
        }
        else {
            stmt.close();
            return 0;
        }
    }

    final public static int lookupOrCreateChain(int releaseID,
                                                char chainCode,
                                                boolean isPeptide) throws Exception {
        int id = lookupChain(releaseID, chainCode);
        if (id>0) {
            return id;
        }
        else {
            Statement stmt = LocalSQL.createStatement();
            stmt.executeUpdate("insert into pdb_chain values (null, "+
                               releaseID+", \""+
                               chainCode+"\", "+
                               (isPeptide ? 1 : 0)+")",
                               Statement.RETURN_GENERATED_KEYS);
            ResultSet rs = stmt.getGeneratedKeys();
            rs.next();
            int rv = rs.getInt(1);
            stmt.close();
            return rv;
        }
    }

    /**
       make a raf for an individual PDB release
    */
    final public static void makeRAF(int pdbReleaseID) throws Exception {
        Statement stmt = LocalSQL.createStatement();
        ResultSet rs = stmt.executeQuery("select xml_path, is_raf_calculated from pdb_local where pdb_release_id="+pdbReleaseID);
        if (!rs.next()) {
            stmt.close();
            return;
        }
	
        String xml = rs.getString(1);
        int isRafCalculated = rs.getInt(2);
        if (isRafCalculated == 2) {
            // "in progress" is believed only while another RAF job
            // for this release is marked as running; the job that
            // called us is one such row.  Otherwise the state was
            // left by an attempt that died, and we take over.
            rs = stmt.executeQuery("select count(*) from job where job_type_id=1 and target_id="+pdbReleaseID+" and running is not null");
            rs.next();
            int nRunning = rs.getInt(1);
            if (nRunning > 1) {
                stmt.close();
                throw new Exception("RAF for PDB release "+pdbReleaseID+" is in progress in another job");
            }
        }

        stmt.executeUpdate("update pdb_local set is_raf_calculated=2 where pdb_release_id="+pdbReleaseID);
        try {
            calcRAF(pdbReleaseID, xml, stmt);
        }
        catch (Exception e) {
            // a failed attempt must not leave "in progress" behind
            try {
                Statement stmt2 = LocalSQL.createStatement();
                stmt2.executeUpdate("update pdb_local set is_raf_calculated=0 where pdb_release_id="+pdbReleaseID);
                stmt2.close();
            }
            catch (Exception e2) {
                e2.printStackTrace();
            }
            throw e;
        }
        stmt.executeUpdate("update pdb_local set is_raf_calculated=1 where pdb_release_id="+pdbReleaseID);
        stmt.close();
    }

    /**
       add chains and RAF lines for an individual PDB release;
       throws an exception if either script fails.
    */
    final private static void calcRAF(int pdbReleaseID,
                                      String xml,
                                      Statement stmt) throws Exception {
        ResultSet rs;
        if (xml == null)
            throw new Exception("no XML file for PDB release "+pdbReleaseID);

        System.out.println("making RAF for "+xml);
        System.out.flush();

        // get all chains
        // (throws if the script failed; an empty result means the
        // script ran to its end and the entry has no usable chain,
        // which is a normal outcome)
        HashMap<Character,String> chains = GetChains.getChainsChecked(xml);
        if (chains.isEmpty()) {
            System.out.println("no chains with a one-letter id in "+xml);
            return;
        }
        if (chains != null) {
            for (Character c : chains.keySet()) {
                char chain = c.charValue();
                String chainType = chains.get(c);
                if (chain=='_')
                    chain = ' ';
		    
                int pos = chainType.indexOf("polypeptide(L)");
                boolean isPeptide = (pos > -1);
		    
                int pdbChainID = lookupOrCreateChain(pdbReleaseID,chain,isPeptide);
            }
        }

        // get all RAF lines
        // (throws if the script failed)
        Vector<String> raf = XML2RAF.getRAFChecked(xml);
        if (raf != null) {
            for (String line : raf) {
                char chain = line.charAt(4);
                if (chain=='_')
                    chain = ' ';
                int pdbChainID = lookupChain(pdbReleaseID,chain);
                if (pdbChainID == 0) {
                    System.out.println("Error looking up chain "+line.substring(0,5));
                }
                else {
                    // check that it's listed as polypeptide
                    rs = stmt.executeQuery("select is_polypeptide from pdb_chain where id="+pdbChainID);
                    rs.next();
                    int poly = rs.getInt(1);
                    if (poly==1) {
                        // A working RAF is an identity-bearing parent row.  Do
                        // not delete/recreate it: stable-chain bindings and
                        // astral_chain rows refer to this ID.
                        rs = stmt.executeQuery("select id, line from raf where " +
                                               "raf_version_id=3 and pdb_chain_id=" + pdbChainID +
                                               " and first_release_id is null and last_release_id is null " +
                                               "order by id");
                        int rafID = 0;
                        String oldLine = null;
                        if (rs.next()) {
                            rafID = rs.getInt(1);
                            oldLine = rs.getString(2);
                            if (rs.next()) {
                                rs.close();
                                throw new Exception("multiple working RAF rows for pdb_chain " + pdbChainID);
                            }
                        }
                        rs.close();

                        if (rafID == 0) {
                            PreparedStatement insertRAF = LocalSQL.prepareStatement(
                                "insert into raf (raf_version_id,pdb_chain_id,first_release_id,last_release_id,line) values (3,?,null,null,?)",
                                Statement.RETURN_GENERATED_KEYS);
                            insertRAF.setInt(1,pdbChainID);
                            insertRAF.setString(2,line);
                            insertRAF.executeUpdate();
                            rs = insertRAF.getGeneratedKeys();
                            rs.next();
                            rafID = rs.getInt(1);
                            rs.close();
                            insertRAF.close();
                        }
                        else if (!line.equals(oldLine)) {
                            PreparedStatement updateRAF = LocalSQL.prepareStatement(
                                "update raf set line=? where id=?");
                            updateRAF.setString(1,line);
                            updateRAF.setInt(2,rafID);
                            updateRAF.executeUpdate();
                            updateRAF.close();
                        }

                        // make job to calculate chain sequence
                        LocalSQL.newJob(6,rafID,null,stmt);
                    }
                }
            }
        }
    }
    
    final public static void main(String argv[]) {
        try {
            LocalSQL.connectRW();
            Statement stmt = LocalSQL.createStatement();

            BufferedReader infile = null;

            boolean done = false;
            while (!done) {
                // pick one entry at a time to work on
                ResultSet rs = stmt.executeQuery("select pdb_release_id from pdb_local where xml_path is not null and is_raf_calculated=0 limit 1");
                int id = 0;
                if (rs.next()) {
                    id = rs.getInt(1);
                }
                else {
                    done = true;
                    break;
                }

                makeRAF(id);
            }
        }
        catch (Exception e) {
            System.out.println("Exception: "+e.getMessage());
            e.printStackTrace();
        }
    }
}
