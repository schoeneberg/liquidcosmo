import numpy as np
import os
import ast

# -- Load a given chain (for a given full filename)
def __ldchain__(filename,verbose=False,precision_mode=False,checkbroken=False,keep_non_markovian=True, fix=False):
  # This should all be effectively equivalent to (but vastly faster and more memory efficient than)
  #arr = np.genfromtxt(filename).T
  if verbose:
    print("liquidcosmo :: Loading chain {}".format(filename))

  # Fast reading of the file to get line count
  def fastread(f):
    f.seek(0)
    # Helper function to put a large file into blocks of decent size
    def blocks(f, size=65536): #2^16
      while True:
        b = f.read(size)
        if not b: break
        yield b
    # use the sum over a generator in order to avoid loading all at once
    return sum(bl.count('\n') for bl in blocks(f))

  # Reading of first line of elements to get number of elems per line
  def get_num_items(f):
    f.seek(0)
    for line in f:
      if line.startswith("#"):
        continue
      else:
        return len(line.split())

  # Putting the actual contents of the file into an array called 'arr' (HAS TO EXIST!!)
  def load_file(f, storage_type, arr, ncols):
      f.seek(0)
      dtype = np.dtype(storage_type)
      i = 0
      nm = 0
      max_rows = len(arr)
      buf = []
      append = buf.append
      fromstring = np.fromstring

      def flush():
          nonlocal i
          if not buf or i >= max_rows:
              buf.clear()
              return
          text = "".join(buf)
          buf.clear()
          vals = fromstring(text, sep=" ", dtype=dtype)
          nrows = min(vals.size // ncols, max_rows - i)
          if nrows > 0:
              end = i + nrows
              arr[i:end] = vals[: nrows * ncols].reshape(nrows, ncols)
              i = end

      for line in f:
          if line[0:1] == "#":
              flush()
              if "update proposal" in line:
                  nm = i
              continue
          if i + len(buf) < max_rows:
              append(line)
              if len(buf) >= 8192:
                  flush()

      flush()
      return i, nm
  def load_file_nonumpy(f, storage_type, arr, ncols=None):
      f.seek(0)
      i = 0
      nm = 0
      max_rows = len(arr)
      startswith = str.startswith
      split = str.split
      cast = storage_type

      for line in f:
          if startswith(line, "#"):
              if "update proposal" in line:
                  nm = i
              continue
          if i >= max_rows:
              break
          arr[i] = [cast(x) for x in split(line)]
          i += 1

      return i, nm

  # Putting the actual contents of the file into an array called 'arr' (HAS TO EXIST!!)
  def load_file_fixing(f, storage_type, numitems, arr, verbose=False):
      f.seek(0)
      i = 0
      nm = 0
      max_rows = len(arr)
      startswith = str.startswith
      split = str.split
      cast = storage_type
      n_cols = numitems

      for line in f:
          if startswith(line, "#"):
              if "update proposal" in line:
                  nm = i
              continue

          items = split(line)
          if len(items) != n_cols:
              if verbose:
                  print(f"liquidcosmo :: Ignoring broken line in file : {line}")
              continue

          try:
              row = [cast(x) for x in items]
          except ValueError:
              continue
          if i >= max_rows:
            break
          arr[i] = row
          i += 1

      return i, nm

  # A check to see if the last line of a file is broken for some reason
  def check_last_line(f,numitems):
    check_last_line = f.seek(0, 2)
    current = f.tell()
    #should be MORE than enough to catch last line (40 characters per item)
    leng = numitems*40
    if current < leng:
      leng=current
    f.seek(current-leng)
    read = f.read(leng)
    if read.count('\n')<1:
      return False
    else:
      return len(read.split("\n")[-1].split())==0 and len(read.split("\n")[-2].split())==numitems

  # The actual code of the function
  with open(filename,"r",encoding="utf-8",errors='ignore') as f:
    linenum = fastread(f)
    numitems = get_num_items(f)
    if linenum<=0 or numitems==0 or numitems==None:
      return []
    if not fix and (checkbroken and not check_last_line(f,numitems)):
      raise Exception("liquidcosmo :: File broken :: {} (last line is not proper) -- try load(..., fix=True)?\n Using fix=True is typically slower, but can fix broken chain files".format(filename))
    # The chain files are usually written at a relatively low precision, allowing us to use low precision representations. However, we still give the user the option to use full precision
    storage_type = (np.float64 if precision_mode == True else np.float32)
    arr = np.empty((linenum,numitems),dtype=storage_type)
    if not fix:
      try:
        real_len, non_markovian = load_file(f,storage_type, arr, numitems) # MODIFIES arr (!!)
      except ValueError as ve:
        raise ValueError("liquidcosmo :: File broken :: {} -- try load(..., fix=True)?\n Using fix=True is typically slower, but can fix broken chain files\n Original error: {}".format(filename, str(ve)))
    else:
      real_len, non_markovian = load_file_fixing(f, storage_type, numitems, arr) # MODIFIES arr (!!)
    if keep_non_markovian:
      arr = arr[:real_len]
    else:
      arr = arr[non_markovian:real_len]

  # Just some verbosity
  if verbose:
    print("liquidcosmo :: Success in loading chain {}".format(filename))

  return arr.T


# -- Get all content of a log file capturing important information about the sampling process
# -- Currently, only montepython log.param files are supported
def _read_log_montepython(path, verbose):
  _log = {}
  try:
    loginfo ={'path':{}}
    parinfo = {}
    arginfo = {}
    lklopts = {}
    with open(os.path.join(path,'log.param')) as logfile:
      line = logfile.readline()
      while line:
        line = line.strip()
        if("#-----CLASS" in line):
          before,after = line.split("(")
          after = after.split(")")[0].strip()
          loginfo["version"] = before.split("CLASS")[1].strip()
          one,two=after.split(",")
          one=one.split(":")
          two=two.split(":")
          if "branch" in one[0]:
            loginfo["branch"]=one[1].strip()
          if "hash" in two[0]:
            loginfo["hash"]=two[1].strip()
        elif line=="" or line[0]=='#':
          line = logfile.readline()
          continue
        elif "data.experiments" in line:
          loginfo["experiments"]=ast.literal_eval(line.split("=")[1])
        elif "data.over_sampling" in line:
          loginfo["oversampling"]=ast.literal_eval(line.split("=")[1])
        elif "data.parameters" in line:
          before,after = line.split("=")
          parname = ast.literal_eval(before.split("[")[1].split("]")[0])
          parinfo[parname] = {}
          afterlist = after.split("[")[1].split("]")[0].split(",")
          if len(afterlist)==6:
            for i in range(len(afterlist)):
              afterlist[i] = afterlist[i].strip()
            parinfo[parname]["initial"]=float(afterlist[0])*float(afterlist[4])
            parinfo[parname]["bound"]=[ast.literal_eval(afterlist[1]),ast.literal_eval(afterlist[2])]
            #if parinfo[parname]["bound"][0] is not None:
            #  parinfo[parname]["bound"][0]*=float(afterlist[4])
            #if parinfo[parname]["bound"][1] is not None:
            #  parinfo[parname]["bound"][1]*=float(afterlist[4])
            parinfo[parname]["initialsigma"]=float(afterlist[3])*float(afterlist[4])
            parinfo[parname]["type"]=ast.literal_eval(afterlist[5])
          else:
            raise Exception("Unknown argument list in log.param line:: "+repr(line))
          if parname[:3]=="log":
            parinfo[parname]['log']=10
          elif parname[:2]=="ln":
            parinfo[parname]['log']=np.e
          else:
            parinfo[parname]['log']=0
        elif "data.cosmo_arguments" in line and "data.path['cosmo']" in line:
          pass
        elif "data.cosmo_arguments" in line and not "update" in line:
          before,after = line.split("=")
          parname = ast.literal_eval(before.split("[")[1].split("]")[0])
          arginfo[parname] = {}
          arginfo[parname]=ast.literal_eval(after.strip())
        elif "data.cosmo_arguments.update" in line:
          loginfo["command"] = ast.literal_eval(line.split("(",1)[1].rsplit(")",1)[0])
        elif "data.emulator" in line:
          if not "emulator" in loginfo:
            loginfo["emulator"] = {}
          before, after = line.split("=")
          emuinfo_par = ast.literal_eval(before.split("[")[1].split("]")[0])
          loginfo["emulator"][emuinfo_par] = after.strip()
        elif "data.path" in line:
          before,after = line.split("=")
          pathname = before.split("[")[1].split("]")[0]
          loginfo['path'][ast.literal_eval(pathname)] = ast.literal_eval(after.strip())
        elif "=" in line:
          before,after = line.split("=")
          lkl,optname = before.strip().split(".")
          try:
            lklopts[lkl]
          except:
            lklopts[lkl] = {}
          if after.strip()=="Ellipsis":
            after = "..."
          lklopts[lkl][optname] = ast.literal_eval(after.strip())
        else:
          raise Exception("Unrecognized line in log.param :\n",repr(line))
        line = logfile.readline()
    if verbose>2:
      print("liquidcosmo :: loginfo = ",loginfo)
      print("liquidcosmo :: parinfo = ",parinfo)
      print("liquidcosmo :: arginfo = ",arginfo)
      print("liquidcosmo :: lklopts = ",lklopts)
    _log = {'loginfo':loginfo,'parinfo':parinfo,'arginfo':arginfo,'lklopts':lklopts}
  except Exception as e:
    print("liquidcosmo :: ERROR reading logfile : ",e)
    _log = {}
  return _log

def _read_log_cobaya(chainprefix):
  _log = {}
  loginfo ={'path':{}}
  parinfo = {}
  arginfo = {}
  lklopts = {}
  with open(chainprefix+'.updated.yaml') as logfile:
    try:
      import yaml
    except ImportError as ie:
      raise Exception("Currently cannot run cobaya analysis without pyyaml, sorry about that! Please run 'pip install pyyaml'") from ie
    logdict = yaml.load(logfile, Loader=yaml.UnsafeLoader)
    lklopts = logdict.pop('likelihood')
    parinfo = logdict.pop('params')
    for pname in parinfo:
      par = parinfo[pname]
      par['bound'] = [None,None]
      if 'prior' in par and 'dist' in par['prior'] and par['prior']['dist'] == 'uniform':
        par['min'] = par['prior'].pop('loc',par['prior'].pop('min',0))
        par['max'] = par['min']+par['prior'].pop('scale',par['prior'].pop('max',1))
      if 'min' in par:
        par['bound'][0]  = par['min']
      if 'max' in par:
        par['bound'][1]  = par['max']
    arginfo = logdict.pop('theory')
    loginfo = logdict
    _log = {'loginfo':loginfo,'parinfo':parinfo,'arginfo':arginfo,'lklopts':lklopts}
  return _log
  
  

def _write_MP_logfile(chain, names, texnames, logfile, counts, fname, codetype="montepython"):
  os.mkdir(fname)
  index = 0
  for i, c in enumerate(counts):
    with open(os.path.join(fname,str(date.today())+"_"+str(c)+"__"+str(i+1)+".txt"),"w") as ofile:
      arr = chain[index:index+c+1]._d
      index+=c
      ofile.write("# "+"\t".join(arr.keys())+"\n")
      for j in range(len(arr['N'])):
        ofile.write("%.4g"%arr['N'][j])
        ofile.write(" %.6g\t"%arr['lnp'][j])
        for k in list(arr.keys())[2:]:
          ofile.write("%.6e\t"%arr[k][j])
        ofile.write("\n")
  with open(os.path.join(fname,str(date.today())+"_"+str(counts[0])+"_.paramnames"),"w") as ofile:
    for k in names[2:]:
      ofile.write("{} {}\n".format(k,texnames[k]))
  if logfile != {}:
    loginfo,parinfo,arginfo,lklopts = logfile['loginfo'],logfile['parinfo'],logfile['arginfo'],logfile['lklopts']
    with open(os.path.join(fname,'log.param'),"w") as logfile:
      logfile.write("#-----CLASS {} (branch: {}, hash: {})-----\n\n".format(loginfo['version'],loginfo['branch'],loginfo['hash']))
      logfile.write("data.experiments=[{}]\n\n".format(",".join("'"+str(x)+"'" for x in loginfo['experiments'])))
      logfile.write("data.over_sampling=[{}]\n\n".format(",".join(str(x) for x in loginfo['oversampling'])))
      for par in parinfo.keys():
        logfile.write("data.parameters['{}'] = [{}, {}, {}, {}, {}, '{}']\n".format(par,parinfo[par]['initial'],parinfo[par]['bound'][0],parinfo[par]['bound'][1],parinfo[par]['initialsigma'],1,parinfo[par]['type']))
      logfile.write("\n")
      for par in arginfo.keys():
        logfile.write("data.cosmo_arguments['{}'] = '{}'\n".format(par,arginfo[par]))
      logfile.write("\n")
      if 'command' in loginfo.keys():
        logfile.write("data.cosmo_arguments.update({})\n".format(str(loginfo['command'])))
      logfile.write("\n")
      for par in loginfo['path'].keys():
        logfile.write("data.path['{}'] = '{}'\n".format(par,loginfo['path'][par]))
      logfile.write("\n")
      for par in lklopts.keys():
        for k in lklopts[par]:
          lklop = lklopts[par][k]
          logfile.write("{}.{} = {}\n".format(par,k,str(lklop) if not isinstance(lklop,str) else "'{}'".format(lklop)))
