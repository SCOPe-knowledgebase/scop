/*
 * Software to build and maintain SCOPe, https://scop.berkeley.edu/
 *
 * Copyright (C) 2026 The Regents of the University of California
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
package gov.lbl.scop.util;

import java.io.*;
import java.nio.channels.*;
import gov.lbl.scop.local.SCOP;

/**
   Limits how many processes on this host do one kind of heavy work
   at the same time.  Each kind has numbered lock files in the
   host's own temporary directory; a process holds an exclusive lock
   on one of them while it works.  The operating system releases the
   lock when the process ends, however it ends.

   Used for thumbnail rendering:  every job daemon takes one queue
   slot, but a render needs several GB of memory, and a render that
   is retried uses every core.
*/
public class HostSlot {
    /**
       where the lock files are; must be on a local disk
    */
    final public static String LOCK_DIR = "/tmp";

    /**
       how long to wait between attempts, in seconds
    */
    final public static int POLL_SECONDS = 20;

    /**
       memory one render is allowed for, and memory left for
       everything else on the host, in GB
    */
    final public static int RENDER_GB = 4;
    final public static int RESERVE_GB = 12;

    private RandomAccessFile file;
    private FileLock lock;
    private String name;

    private HostSlot(RandomAccessFile file, FileLock lock, String name) {
        this.file = file;
        this.lock = lock;
        this.name = name;
    }

    /**
       Take one of the limit slots of this kind on this host; waits
       until one is free.
    */
    final public static HostSlot acquire(String kind, int limit) throws Exception {
        if (limit < 1)
            limit = 1;
        boolean said = false;
        while (true) {
            for (int i=1; i<=limit; i++) {
                String name = LOCK_DIR+"/scop-"+kind+"."+i+".lock";
                RandomAccessFile f = null;
                try {
                    File lockFile = new File(name);
                    f = new RandomAccessFile(lockFile, "rw");
                    // other users' daemons must be able to use it
                    lockFile.setReadable(true, false);
                    lockFile.setWritable(true, false);
                    FileLock l = f.getChannel().tryLock();
                    if (l != null) {
                        System.out.println("holding "+name);
                        return new HostSlot(f, l, name);
                    }
                }
                catch (OverlappingFileLockException e) {
                    // held by this process
                }
                if (f != null)
                    f.close();
            }
            if (!said) {
                System.out.println("waiting for one of "+limit+" '"+kind+"' slots on this host");
                said = true;
            }
            Thread.sleep(1000L * POLL_SECONDS);
        }
    }

    final public void release() {
        try {
            lock.release();
            file.close();
        }
        catch (IOException e) {
            System.out.println("could not release "+name+": "+e.getMessage());
        }
    }

    /**
       How many single-core renders this host may run at once:  the
       property render.slots.HOST or render.slots if set, otherwise
       what its memory allows.
    */
    final public static int renderSlots() {
        String host = null;
        try {
            host = java.net.InetAddress.getLocalHost().getHostName();
            int pos = host.indexOf('.');
            if (pos > 0)
                host = host.substring(0, pos);
        }
        catch (Exception e) {
        }
        String[] keys = { "render.slots."+host, "render.slots" };
        for (String key : keys) {
            String value = SCOP.getProperty(key);
            if (value != null) {
                try {
                    int n = Integer.parseInt(value.trim());
                    if (n >= 1)
                        return n;
                }
                catch (NumberFormatException e) {
                }
            }
        }
        long totalKB = 0;
        try {
            BufferedReader in = new BufferedReader(new FileReader("/proc/meminfo"));
            String line;
            while ((line = in.readLine()) != null) {
                if (line.startsWith("MemTotal:")) {
                    String[] f = line.trim().split("\\s+");
                    totalKB = Long.parseLong(f[1]);
                    break;
                }
            }
            in.close();
        }
        catch (Exception e) {
        }
        int n = (int)((totalKB / (1024L * 1024L) - RESERVE_GB) / RENDER_GB);
        return (n < 1 ? 1 : n);
    }

    /**
       test:  HostSlot kind limit seconds
    */
    final public static void main(String[] argv) throws Exception {
        if (argv.length == 0) {
            System.out.println("render slots on this host: "+renderSlots());
            return;
        }
        HostSlot s = acquire(argv[0], Integer.parseInt(argv[1]));
        Thread.sleep(1000L * Integer.parseInt(argv[2]));
        s.release();
        System.out.println("released");
    }
}
