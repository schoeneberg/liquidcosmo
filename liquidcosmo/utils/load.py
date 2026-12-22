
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
