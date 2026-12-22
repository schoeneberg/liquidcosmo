import numpy as np

_round_exponential_max = 5
_round_exponential_min = -5
def round_reasonable(val, errp=None,errm=None , digits=1, equalize=0.0):
  if np.isnan(val):
    return "NaN"
  if np.isinf(val):
    return "INF"
  # Do some accounting a priori
  if digits<0:
    raise ValueError("Cannot print negative number of significant digits")
  if errm is not None and errp is None:
    raise ValueError("Cannot give only negative but no positive error bar")
  # Check for arrays instead of values, convert individually
  if isinstance(val,(list,tuple,np.ndarray)):
    if errp and not isinstance(errp,(list,tuple,np.ndarray)) and not len(errp)==len(val):
      raise ValueError("Cannot pass a list of vals but only a single errp")
    if errm and not isinstance(errm,(list,tuple,np.ndarray)) and not len(errp)==len(val):
      raise ValueError("Cannot pass a list of vals but only a single errm")
    return [round_reasonable(v,errp=(errp[iv] if errp else None),errm=(errm[iv] if errm else None),digits=digits) for iv,v in enumerate(val)]
  # Only value, no errors
  if errp is None:
    if val==0:
      first_sigfig = 0
    else:
      first_sigfig = int(np.floor(np.log10(np.abs(val))))
    if first_sigfig < _round_exponential_min or first_sigfig > _round_exponential_max:
      return "{:.{acc}f}".format(val*10**(-first_sigfig),acc=digits)+" \cdot 10^{"+str(first_sigfig)+"}"
    else:
      return "{:.{acc}f}".format(val,acc=-first_sigfig+digits)
  # Symmetric error
  elif errm is None:
    if errp<0:
      raise ValueError("Cannot pass negative errp")
    # error = 0 is equivalent to no error
    if errp==0:
      return round_reasonable(val, errp=None,errm=None , digits=digits)
    # Use error sigfig to do rest
    first_sigfig = int(np.floor(np.log10(np.abs(errp))))
    if first_sigfig < _round_exponential_min or first_sigfig > _round_exponential_max:
      return "("+"{:.{acc}f}".format(val*10**(-first_sigfig),acc=digits)+" \pm "+"{:.{acc}f}".format(errp*10**(-first_sigfig),acc=digits)+") \cdot 10^{"+str(first_sigfig)+"}"
    else:
      return "{:.{acc}f}".format(val,acc=-first_sigfig+digits)+" \pm "+"{:.{acc}f}".format(errp,acc=-first_sigfig+digits)
  else:
    if errp<0:
      raise ValueError("Cannot pass negative errp")
    if errm<0:
      errm=-errm
    if errp==0 and errm==0:
      return round_reasonable(val, errp=None,errm=None , digits=digits)
    if errp==0:
      errp_sigfig = 0
    else:
      errp_sigfig = int(np.floor(np.log10(np.abs(errp))))
    if errm==0:
      errm_sigfig = 0
    else:
      errm_sigfig = int(np.floor(np.log10(np.abs(errm))))
    # Choose the LARGER error for the significant digit
    first_sigfig = max(errp_sigfig,errm_sigfig)
    if equalize != 0.:
      if np.abs(errm*10**(-first_sigfig+digits)-errp*10**(-first_sigfig+digits))<equalize:
        return round_reasonable(val, errp=(errp+errm)/2.,errm=(errp+errm)/2. , digits=digits, equalize=0.)
    if first_sigfig < _round_exponential_min or first_sigfig > _round_exponential_max:
      pluserrstr = "{:.{acc}f}".format(errp*10**(-first_sigfig),acc=digits)
      minuserrstr = "{:.{acc}f}".format(errm*10**(-first_sigfig),acc=digits)
      if pluserrstr!=minuserrstr:
        return "({"+"{:.{acc}f}".format(val*10**(-first_sigfig),acc=digits)+"}^{+"+pluserrstr+"}_{-"+minuserrstr+"}"+") \cdot 10^{"+str(first_sigfig)+"}"
      else:
        return "("+"{:.{acc}f}".format(val*10**(-first_sigfig),acc=digits)+" \pm "+pluserrstr+") \cdot 10^{"+str(first_sigfig)+"}"
    else:
      if -first_sigfig+digits > 0:
        pluserrstr = "{:.{acc}f}".format(errp,acc=-first_sigfig+digits)
        minuserrstr = "{:.{acc}f}".format(errm,acc=-first_sigfig+digits)
        if pluserrstr!=minuserrstr:
          return "{"+"{:.{acc}f}".format(val,acc=-first_sigfig+digits)+"}^{+"+pluserrstr+"}_{-"+minuserrstr+"}"
        else:
          return "{:.{acc}f}".format(val,acc=-first_sigfig+digits)+" \pm "+"{:.{acc}f}".format(errp,acc=-first_sigfig+digits)
      else:
        error_factor = 10**(first_sigfig-digits)
        round_errp = int(round(errp/error_factor))*error_factor
        round_errm = int(round(errm/error_factor))*error_factor
        round_val = int(round(val/error_factor))*error_factor
        if round_errp!=round_errm:
          return "{"+"{:d}".format(round_val)+"}^{+"+"{:d}".format(round_errp)+"}_{-"+"{:d}".format(round_errm)+"}"
        else:
          return "{:d}".format(round_val)+" \pm "+"{:d}".format(round_errp)

def tex_convert(constr,withdollar,mean,texname=None,name=None,equalize=2.5):
  string = ""
  if constr[1]=="unconstrained":
    string= (texname+" " if texname is not None else "") +"unconstrained"
  elif constr[1]==">":
    string= (texname+" " if texname is not None else "") +"> "+round_reasonable(constr[0][0])
  elif constr[1]=="<":
    string= (texname+" " if texname is not None else "") +"< "+round_reasonable(constr[0][1])
  elif constr[1]=="+-":
    string= (texname+" = " if texname is not None else "") +round_reasonable(mean,errp=constr[0][1]-mean,errm=mean-constr[0][0],equalize=equalize)
  if withdollar:
    string = "$"+string+"$"
  if name is not None:
    string = name+":"+string
  return string
  
  

def _recursive_rectify(name):
  name = name.replace(" ","")
  idx = name.find("_")
  if idx>=0:
    # Catch only trailing '_' character
    if idx==len(name)-1:
      return name+"{}"
    # Catch almost-trailing "_", always a problem
    if idx==len(name)-2:
      if name[-1]=='_':
        return name[:-2]+r"\_\_"
      elif name[-1]=="{":
        return name[:-2]+"}"
      elif name[-1]=="{":
        return name[:-2]+"{"
      else:
        return name
      return name[:-2]+r"\_"+name[-1]
    # Catch { after underscore, so latex treats everything inside {...} as its own thing
    if name[idx+1]=='{':
      depth = 1
      idxclose = -1
      for i in range(len(name)-idx-2):
        if name[idx+2+i]=='{':
          depth+=1
        elif name[idx+2+i]=='}':
          depth-=1
        if depth==0:
          idxclose = i
          break
      if idxclose>=0:
        subthing = _recursive_rectify(name[idx+2:idx+2+idxclose])
        if idx+2+idxclose==len(name)-1:
          return name[:idx+2]+subthing+"}"
        if name[idx+2+idxclose+1]=='_':
          return name[:idx+2]+subthing+r"}\_"+_recursive_rectify(name[idx+2+idxclose+2:])
        return name[:idx+2]+subthing+"}"+_recursive_rectify(name[idx+2+idxclose+1:])
      else:
        return name[:idx+1]+"{}"+_recursive_rectify(name[idx+2:])
    # Catch double underscore -> In this case, they all have to be escaped
    if name[idx+1]=='_':
      return name[:idx]+r"\_\_"+_recursive_rectify(name[idx+2:])
    # If none of the above, check if there's another underscore two positions apart
    if name[idx+2]=='_':
      return name[:idx+2]+r"\_"+_recursive_rectify(name[idx+3:])
    return name[:idx+1]+_recursive_rectify(name[idx+1:])
  else:
    return name

def _rectify_control_characters(name):
  replacedict = {"\n":r"\n","\t":r"\t","\a":r"\a","\r":r"\r"}
  for re, rp in replacedict.items():
    if re in name:
      print(r"liquidcosmo :: /!\ warning, found control character '{}' in your variable name, turning into '{}'. Use r'name' strings to silence this warning!".format(rp,"'+'".join(list(rp))))
      name = name.replace(re,rp)
  return name
